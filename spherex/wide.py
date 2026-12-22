"""Wide survey: extract and score with the frozen round 2 detector, results sealed.

Works through lists/wide.csv in priority order; finished stars are skipped, so the
workflow can be started again until the list is done. Logs carry counts only."""
import argparse, base64, glob, hashlib, json, logging, os, sys, time, warnings
import detect2, rule2, store
from extract import extract, load_rows, pack, read_list
from search import seal

FROZEN = {"detect2.py": "23ad8b52d313f37656aeca9b76a3afc4a7d70b40471d518947b5c0500c0c91e3", "rule2.py": "96dd9331dec4dbe18b95f6eb75ac292a829e64c2ac44586d4d331dd7df258019"}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--shard", type=int, required=True)
    a.add_argument("--nshard", type=int, default=8)
    a.add_argument("--out", required=True)
    a.add_argument("--limit", type=int, default=10 ** 6)
    a.add_argument("--nopush", action="store_true")
    a = a.parse_args()
    warnings.filterwarnings("ignore")
    logging.disable(50)
    here = os.path.dirname(os.path.abspath(__file__))
    for f, h in FROZEN.items():
        if hashlib.sha256(open(os.path.join(here, f), "rb").read()).hexdigest() != h:
            sys.exit("detector differs from the frozen one")
    lib = detect2.Library.load(os.path.join(here, "templates2.npz"))
    d = os.path.join(a.out, "wide", f"shard{a.shard}")
    os.makedirs(d, exist_ok=True)
    push = (lambda m: None) if a.nopush else (lambda m: store.push(a.out, m))
    budget = float(os.environ.get("BUDGET_MIN", "300")) * 60
    t0 = last = time.time()
    ok = failed = 0
    mine = list(enumerate(read_list("wide")))[a.shard::a.nshard]
    for i, t in mine[:a.limit]:
        key = f"{i:05d}"
        if glob.glob(os.path.join(d, key + ".*age")):
            continue
        if time.time() - t0 > budget:
            break
        tmp = f"/tmp/w{a.shard}.npz"
        try:
            raw = pack(extract(t))
            open(tmp, "wb").write(raw)
            r = detect2.analyse_star(load_rows(tmp), lib, False)
            r.pop("bins", None)
            ch = rule2.channels(r)
            near = r.get("ok") and r["sn"] >= 3 and (r["V"] > 1.7 or r["S"] > 40)
            o = dict(index=i, star=t, res=r, channels=ch,
                     npz=base64.b64encode(raw).decode() if ch or near else "")
            seal(os.path.join(d, key + ".age"), json.loads(json.dumps(o, default=float)))
            ok += 1
        except Exception as e:
            seal(os.path.join(d, key + ".fail.age"), dict(index=i, star=t, reason=f"{type(e).__name__}: {str(e)[:200]}"))
            failed += 1
        print(f"{ok + failed} of {len(mine)}", flush=True)
        if time.time() - last > 1500:
            push(f"wide shard {a.shard}: {ok} done, {failed} failed")
            last = time.time()
    push(f"wide shard {a.shard}: {ok} done, {failed} failed")


if __name__ == "__main__":
    try:
        main()
    except BaseException as e:      # a traceback could carry star data
        sys.exit(f"wide survey stopped: {type(e).__name__} {e if isinstance(e, SystemExit) else ''}")
