"""SearchChev channel 21, follow-up 2: fetch Gaia DR4 epoch BP/RP (XP) spectra through the ESA DataLink service.

Targets: the 42 transients reported to TNS (archsn/specz_targets.csv, positions public) plus a control set of
supernovae announced by Gaia Science Alerts with published types, used to show the classification method works.
Gaia DR4 serves epoch XP spectra only through DataLink (no bulk files), and the ESA archive is often busy, so this
script is patient: it retries with growing waits, keeps every file it gets, and resumes from what is already saved.

usage: python xpfetch.py OUTDIR BUDGET_SECONDS
OUTDIR/xp/<source_id>.* raw DataLink products; OUTDIR/links/<source_id>.xml link lists; OUTDIR/targets.csv;
OUTDIR/status.csv (source_id, role, state, n_files, note); OUTDIR/log.txt.
"""
import os, sys, time, io, re, random, traceback
import requests, pandas as pd

OUT, BUDGET = sys.argv[1], float(sys.argv[2])
T0 = time.time()
LINKS = "https://gea.esac.esa.int/data-server/datalink/links"
os.makedirs(f"{OUT}/xp", exist_ok=True); os.makedirs(f"{OUT}/links", exist_ok=True)
LOG = open(f"{OUT}/log.txt", "a")
S = requests.Session(); S.headers["User-Agent"] = "SearchChev-archsn (github.com/deepnilray/SearchChev)"

def log(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

def left(): return BUDGET - (time.time() - T0)

def get(url, params=None, tries=8):
    """GET with patience for a busy archive: waits 30 s, 60 s, ... up to 15 min between tries."""
    for k in range(tries):
        if left() < 120: raise TimeoutError("budget")
        try:
            r = S.get(url, params=params, timeout=300)
            if r.status_code == 200 and r.content: return r
            log("  http", r.status_code, url[:90])
            if r.status_code in (400, 404): return r
        except requests.RequestException as e:
            log("  error", type(e).__name__, str(e)[:120])
        time.sleep(max(0, min(min(900, 30 * 2 ** k) * (0.8 + 0.4 * random.random()), left() - 100)))
    raise RuntimeError("gave up after retries")

def controls():
    """Gaia-alerted supernovae with a published type (Ia or II family) from the Gaia alerts index."""
    al = pd.read_csv("archsn/alerts_cache.csv", dtype={"source_id": str}) if os.path.exists("archsn/alerts_cache.csv") else None
    try:
        r = S.get("https://gsaweb.ast.cam.ac.uk/alerts/alertsindex.csv", timeout=120); r.raise_for_status()
        g = pd.read_csv(io.StringIO(r.text), on_bad_lines="skip", skipinitialspace=True); g.columns = [c.strip("# ").strip() for c in g.columns]
    except Exception as e:
        log("alerts index unavailable:", e); return pd.DataFrame(columns=["source_id", "tns_name", "role"])
    name = next(c for c in g.columns if c.lower() == "name")
    com = next((c for c in g.columns if c.lower() == "comment"), None)
    cls = next((c for c in g.columns if c.lower() in ("class", "classification")), None)
    g[name] = g[name].astype(str).str.strip()
    # the Class column is authoritative; free-text Comment only when Class is empty/unknown
    c1 = g[cls].fillna("").astype(str) if cls else pd.Series("", index=g.index)
    c2 = g[com].fillna("").astype(str) if com else pd.Series("", index=g.index)
    txt = c1.where(c1.str.contains("SN", case=False), c1 + " " + c2.where(~c2.str.contains(r"\b(?:not|no|non)\b", case=False), ""))
    g["type"] = None
    g.loc[txt.str.contains(r"\bSN ?Ia\b", case=False, regex=True), "type"] = "Ia"
    g.loc[txt.str.contains(r"\bSN ?II", case=False, regex=True) & g["type"].isna(), "type"] = "II"
    g = g[g.type.notna()]
    if al is None: log("no alerts_cache.csv"); return pd.DataFrame(columns=["source_id", "tns_name", "role"])
    al["name"] = al["name"].astype(str).str.strip(); al = al.dropna(subset=["source_id"]).drop_duplicates("name")
    m = g.merge(al[["source_id", "name"]], left_on=name, right_on="name")
    if "AlertMag" in m.columns: m = m.sort_values("AlertMag", key=pd.to_numeric, kind="stable")  # bright ones are likelier to have XP
    pick = pd.concat([m[m.type == "Ia"].head(25), m[m.type == "II"].head(25)])
    log(f"controls: {len(pick)} ({(pick.type=='Ia').sum()} Ia, {(pick.type=='II').sum()} II)")
    return pd.DataFrame(dict(source_id=pick.source_id.astype(str), tns_name=pick[name], role="control_" + pick.type))

def fetch(sid):
    """Download every epoch-XP product DataLink lists for one source; return number of files saved."""
    have = [f for f in os.listdir(f"{OUT}/xp") if f.startswith(sid + ".")]
    if have: return len(have), "already saved"
    r = get(LINKS, dict(ID=f"Gaia DR4 {sid}"))
    if r.status_code != 200: return 0, f"datalink http {r.status_code}"
    open(f"{OUT}/links/{sid}.xml", "wb").write(r.content)
    from astropy.io.votable import parse_single_table
    t = parse_single_table(io.BytesIO(r.content)).to_table()
    cols = [c for c in t.colnames if c.lower() not in ("id", "error_message")]
    def txt(x): return " ".join(str(x[c]) for c in cols)
    ok = lambda x: str(x["access_url"]).startswith("http") if "access_url" in t.colnames else False
    # DR3 retrieval types: XP_CONTINUOUS, XP_SAMPLED, EPOCH_PHOTOMETRY; DR4 epoch XP naming is unconfirmed -> any XP product,
    # epoch-labelled ones first (mean-spectrum files are kept too; they are small and harmless)
    rows = [x for x in t if ok(x) and re.search(r"\bxp|xp_|_xp|bp.?rp", txt(x), re.I)]
    rows.sort(key=lambda x: not re.search(r"epoch", txt(x), re.I))
    if not rows:
        kinds = sorted({str(x[c]) for x in t for c in t.colnames if c in ("description", "content_qualifier", "semantics")})
        return 0, "no XP epoch link; link kinds: " + "; ".join(kinds)[:400]
    got = []  # download everything first, write only when complete, so a budget stop never leaves a partial source
    for x in rows:
        d = get(str(x["access_url"]))
        if d.status_code != 200: continue
        ext = {"application/zip": "zip", "application/x-votable+xml": "xml", "text/csv": "csv"}.get(
            d.headers.get("content-type", "").split(";")[0], "bin")
        got.append((ext, d.content))
    for n, (ext, c) in enumerate(got): open(f"{OUT}/xp/{sid}.{n}.{ext}", "wb").write(c)
    return len(got), f"{len(got)} file(s)"

def main():
    tg = pd.read_csv("archsn/specz_targets.csv", dtype={"source_id": str})[["source_id", "tns_name"]].assign(role="target")
    allt = pd.concat([tg, controls()], ignore_index=True).drop_duplicates("source_id")
    allt.to_csv(f"{OUT}/targets.csv", index=False)
    st = []
    for x in allt.itertuples():
        if left() < 300: st.append((x.source_id, x.role, "PENDING", 0, "budget")); continue
        try:
            n, note = fetch(x.source_id); state = "OK" if n else "NO_XP"
        except TimeoutError:
            n, note, state = 0, "budget", "PENDING"
        except Exception as e:
            n, note, state = 0, f"{type(e).__name__}: {str(e)[:150]}", "UNAVAILABLE"
        log(x.tns_name, x.source_id, x.role, state, note); st.append((x.source_id, x.role, state, n, note))
    pd.DataFrame(st, columns=["source_id", "role", "state", "n_files", "note"]).to_csv(f"{OUT}/status.csv", index=False)
    s = pd.DataFrame(st, columns=["source_id", "role", "state", "n_files", "note"])
    log("SUMMARY", s.groupby(["role", "state"]).size().to_dict())

if __name__ == "__main__":
    try: main()
    except Exception: log(traceback.format_exc()); raise
