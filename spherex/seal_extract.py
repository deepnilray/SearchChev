"""Extract the search stars only. No scoring: every spectrum is sealed to the owner's
age key and the log carries counts only, so the detector can be finished blind.

usage: python seal_extract.py --shard I --nshard 4 --out RESULTS_WORKTREE
"""
import argparse, base64, glob, json, os, sys, time, warnings, logging
import store
from extract import extract, read_list, pack
from search import seal


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--shard", type=int, required=True)
    a.add_argument("--nshard", type=int, default=4)
    a.add_argument("--out", required=True)
    a = a.parse_args()
    warnings.filterwarnings("ignore")
    logging.disable(50)
    d = os.path.join(a.out, "sealed", f"shard{a.shard}")
    os.makedirs(d, exist_ok=True)
    mine = list(enumerate(read_list("search")))[a.shard::a.nshard]
    budget = float(os.environ.get("BUDGET_MIN", "300")) * 60
    t0 = last = time.time()
    done = failed = 0
    for i, t in mine:
        key = f"{i:04d}"
        if glob.glob(os.path.join(a.out, "sealed", "*", key + ".age")):
            continue
        if time.time() - t0 > budget:
            break
        try:
            r = extract(t)
            seal(os.path.join(d, key + ".age"), dict(index=i, star=t, npz=base64.b64encode(pack(r)).decode()))
            if os.path.exists(os.path.join(d, key + ".fail.age")):
                os.remove(os.path.join(d, key + ".fail.age"))
            done += 1
        except Exception as e:
            seal(os.path.join(d, key + ".fail.age"), dict(index=i, star=t, reason=f"{type(e).__name__}: {str(e)[:300]}"))
            failed += 1
        print(f"{done + failed} of {len(mine)}", flush=True)
        if time.time() - last > 1200:
            store.push(a.out, f"sealed shard {a.shard}: {done} done, {failed} failed")
            last = time.time()
    store.push(a.out, f"sealed shard {a.shard}: {done} done, {failed} failed")


if __name__ == "__main__":
    try:
        main()
    except BaseException as e:      # never print a traceback: it can carry star data
        sys.exit(f"sealed extraction stopped: {type(e).__name__}")
