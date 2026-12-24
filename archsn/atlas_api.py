"""ATLAS forced photometry through the official API (fallingstar-data.com/forcedphot/apiguide).

Modes:
  submit  - queue one task per line of the sealed position list (comment blank, difference images,
            no email), then keep collecting results until the time budget runs out.
  collect - poll unfinished tasks and download finished results.

Never double-submits: state is sealed and saved after every POST, a POST is never resent when its
outcome is unknown (left as "sending"), and before submitting the script reconciles with the
account's own task list on the server. Positions, task URLs and results are written only as
age-sealed files (master + rekey recipients); logs and counts.csv carry numbers only.
"""
import os, sys, json, time, pathlib, argparse
import requests, pyrage
from pyrage import x25519

BASE = "https://fallingstar-data.com/forcedphot"
KEYS = [x25519.Identity.from_str(l.strip()) for l in os.environ.get("SEARCHCHEV_AGE_KEY", "").splitlines()
        if l.strip().startswith("AGE-SECRET-KEY")]
RCPT = [x25519.Recipient.from_str(open(p).read().strip())
        for p in ("SEAL_RECIPIENT", "archsn/keys/rekey_recipient.txt")]


def unseal(p):
    return pyrage.decrypt(pathlib.Path(p).read_bytes(), KEYS)


def seal(data: bytes, p):
    p = pathlib.Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(pyrage.encrypt(data, RCPT))


def save_state(st, p):
    p = pathlib.Path(p); tmp = p.with_name("state.tmp.age")
    seal(json.dumps(st).encode(), tmp); os.replace(tmp, p)


def load_state(p):
    return json.loads(unseal(p)) if pathlib.Path(p).exists() else {}


def token():
    u, pw = os.environ.get("ATLAS_USER"), os.environ.get("ATLAS_PASS")
    if not u or not pw:
        sys.exit("ATLAS_USER / ATLAS_PASS secrets are not set")
    r = requests.post(f"{BASE}/api-token-auth/", data={"username": u, "password": pw}, timeout=60)
    if r.status_code != 200:
        sys.exit(f"ATLAS login failed (HTTP {r.status_code})")
    return r.json()["token"]


def call(method, url, H, deadline, **kw):
    """429 -> wait Retry-After. GET: retry network/5xx. POST: never resend when the outcome is unknown."""
    r = None
    for k in range(40):
        try:
            r = requests.request(method, url, headers=H, timeout=120, **kw)
        except requests.RequestException:
            r = None
        if r is not None and r.status_code != 429 and r.status_code < 500:
            return r
        if method == "POST" and (r is None or r.status_code >= 500):
            return None
        wait = (int(r.headers.get("Retry-After", 10)) + 1) if (r is not None and r.status_code == 429) else min(30 * (k + 1), 300)
        if time.time() + wait > deadline:
            return None
        time.sleep(wait)
    return None


def key(ra, dec, m0, m1):
    return tuple(round(float(x), 4) for x in (ra, dec, m0, m1))


def counts(st, outdir):
    c = {"lines": len(st), "not_submitted": 0, "unknown": 0, "queued": 0, "done": 0, "failed": 0}
    for v in st.values():
        s = v.get("status", "new")
        c["not_submitted" if s == "new" else "unknown" if s == "sending" else s] += 1
    (pathlib.Path(outdir) / "counts.csv").write_text("state,n\n" + "".join(f"{k},{n}\n" for k, n in c.items()))
    print(c)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["submit", "collect"])
    ap.add_argument("--input", default="archsn/private/atlas2_in.txt.age")
    ap.add_argument("--out", required=True)
    ap.add_argument("--minutes", type=float, default=290)
    a = ap.parse_args()
    try:
        pyrage.decrypt(pyrage.encrypt(b"x", RCPT), KEYS)
    except Exception:
        sys.exit("SEARCHCHEV_AGE_KEY is missing or does not match the seal recipients")
    t_end = time.time() + 60 * a.minutes
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    sp = out / "state.json.age"
    st = load_state(sp)
    H = {"Authorization": f"Token {token()}", "Accept": "application/json"}
    stop = None

    if a.mode == "submit":
        lines = [l.split() for l in unseal(a.input).decode().splitlines() if l.strip() and not l.startswith("#")]
        if len({tuple(l) for l in lines}) != len(lines):
            sys.exit("duplicate lines in input; not submitting")
        for i, (ra, dec, m0, m1) in enumerate(lines):
            st.setdefault(str(i), {"ra": ra, "dec": dec, "mjd_min": m0, "mjd_max": m1, "status": "new"})
        # reconcile with the account's own tasks already on the server
        url, tasks = f"{BASE}/queue/", []
        while url:
            r = call("GET", url, H, t_end)
            if r is None or r.status_code != 200:
                sys.exit("cannot list existing tasks; not submitting")
            j = r.json()
            tasks += j.get("results", []); url = j.get("next")
        have = {}
        for t in tasks:
            try:
                have[key(t["ra"], t["dec"], t["mjd_min"], t["mjd_max"])] = t.get("url") or f"{BASE}/queue/{t['id']}/"
            except (KeyError, TypeError, ValueError):
                pass
        for v in st.values():
            k = key(v["ra"], v["dec"], v["mjd_min"], v["mjd_max"])
            if v["status"] in ("new", "sending") and k in have:
                v["url"], v["status"] = have[k], "queued"
        save_state(st, sp)
        print("already on server:", sum(1 for v in st.values() if v["status"] == "queued"))
        n = 0
        for i, v in sorted(st.items(), key=lambda kv: int(kv[0])):
            if v["status"] != "new" or time.time() > t_end:
                continue
            v["status"] = "sending"; save_state(st, sp)
            r = call("POST", f"{BASE}/queue/", H, t_end, data={
                "ra": v["ra"], "dec": v["dec"], "mjd_min": v["mjd_min"], "mjd_max": v["mjd_max"],
                "use_reduced": "false", "send_email": "false", "comment": ""})
            if r is None:
                save_state(st, sp); continue
            if r.status_code == 201:
                v["url"] = r.json()["url"]; v["status"] = "queued"; n += 1
            else:
                v["status"] = "new"; v["last_http"] = r.status_code
            save_state(st, sp)
            if r.status_code != 201:
                stop = f"submit stopped, HTTP {r.status_code}"; break
        print("submitted this run:", n)

    # collect until the time budget runs out (submit mode keeps polling too)
    got = 0
    while True:
        pending = [v for v in st.values() if v.get("status") == "queued"]
        for v in pending:
            if time.time() > t_end:
                break
            r = call("GET", v["url"], H, t_end)
            if r is None:
                continue
            if r.status_code == 404:
                v["status"] = "failed"; v["err"] = "task gone"; continue
            if r.status_code != 200:
                continue
            j = r.json()
            if not j.get("finishtimestamp"):
                continue
            if j.get("error_msg"):
                v["status"] = "failed"; v["err"] = j["error_msg"]; continue
            if not j.get("result_url"):
                v["status"] = "failed"; v["err"] = "no result_url"; continue
            rr = call("GET", j["result_url"], H, t_end)
            if rr is not None and rr.status_code == 200:
                i = next(k for k, x in st.items() if x is v)
                seal(rr.content, out / "res" / f"line{int(i):04d}.txt.age")
                v["status"] = "done"; got += 1
        save_state(st, sp)
        if not any(v.get("status") == "queued" for v in st.values()) or time.time() + 600 > t_end:
            break
        time.sleep(600)
    print("results collected this run:", got)
    counts(st, out)
    if stop:
        sys.exit(stop)


if __name__ == "__main__":
    main()
