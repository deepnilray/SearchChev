"""One shard of the control, template and positive extractions (resumable).

usage: python run_controls.py --shard I --nshard 4 --out RESULTS_WORKTREE [--push]
"""
import argparse, glob, json, os, time
from extract import extract, read_list, pack
import store

LISTS = tuple(os.environ.get("LISTS", "templates,ctrl_wdm,ctrl_wd,pos").split(","))


def todo(shard, nshard):
    stars = [(n, i, t) for n in LISTS for i, t in enumerate(read_list(n))]
    return stars[shard::nshard], len(stars)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--shard", type=int, required=True)
    a.add_argument("--nshard", type=int, default=4)
    a.add_argument("--out", required=True)
    a.add_argument("--push", action="store_true")
    a = a.parse_args()
    d = os.path.join(a.out, "data", os.environ.get("SHARD_DIR") or f"shard{a.shard}")
    os.makedirs(d, exist_ok=True)
    mine, _ = todo(a.shard, a.nshard)
    budget = float(os.environ.get("BUDGET_MIN", "300")) * 60
    t0 = last = time.time()
    done = failed = skipped = 0
    for name, i, t in mine:
        key = f"{name}_{i:04d}"
        if glob.glob(os.path.join(a.out, "data", "*", key + ".npz")):
            skipped += 1
            continue
        if time.time() - t0 > budget:
            break
        status = os.path.join(d, key + ".json")
        try:
            r = extract(t)
            with open(os.path.join(d, key + ".npz"), "wb") as f:
                f.write(pack(r))
            info = dict(ok=True, rows=len(r["rows"]),
                        **{k: r[k] for k in ("nimg", "nerr", "nblank", "ncircle")})
            done += 1
        except Exception as e:
            info = dict(ok=False, reason=f"{type(e).__name__}: {str(e)[:200]}")
            failed += 1
        with open(status, "w") as f:
            json.dump(dict(name=t["name"], **info), f)
        print(key, "ok" if info["ok"] else "FAILED " + info["reason"], flush=True)
        if a.push and time.time() - last > 1200:
            store.push(a.out, f"controls shard {a.shard}: {done} ok, {failed} failed")
            last = time.time()
    if a.push:
        store.push(a.out, f"controls shard {a.shard}: {done} ok, {failed} failed")
    left = len(mine) - done - failed - skipped
    print(f"shard {a.shard}: {done} ok, {failed} failed, {skipped} already done, {left} not reached")


if __name__ == "__main__":
    main()
