"""Second pass over the wide list: keep a small binned spectrum of every star, sealed.

usage: python bins.py --shard I --nshard N --out RESULTS_WORKTREE [--limit K]
Logs carry counts only. Nothing is scored here.
"""
import argparse, glob, json, logging, os, time, warnings
import numpy as np
import detect2
from extract import extract, load_rows, pack, read_list
from search import seal


def small(rows, nb=102):
    """Binned target flux and error for all dates, early dates and late dates, plus blank median."""
    t = rows[rows[:, 0] == 0]
    mid = np.median(t[:, 5])
    l, y, e, bl = detect2.spectrum(rows, nb)
    out = dict(l=l, y=y, e=e, n=len(t))
    for k, m in (("early", t[:, 5] < mid), ("late", t[:, 5] >= mid)):
        b = detect2.binned(t[m], nb)
        out[k], out[k + "_e"] = b[:, 0], b[:, 1]
    out["blank"] = np.nanmedian(bl, axis=0) if len(bl) else []
    return {k: v if isinstance(v, int) else [None if not np.isfinite(x) else float("%.5g" % x) for x in v]
            for k, v in out.items()}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--shard", type=int, required=True)
    a.add_argument("--nshard", type=int, default=24)
    a.add_argument("--out", required=True)
    a.add_argument("--limit", type=int, default=None)
    a = a.parse_args()
    warnings.filterwarnings("ignore")
    logging.disable(50)
    d = os.path.join(a.out, "bins", f"shard{a.shard}")
    os.makedirs(d, exist_ok=True)
    budget = float(os.environ.get("BUDGET_MIN", "300")) * 60
    t0 = time.time()
    mine = list(enumerate(read_list("wide")))[a.shard::a.nshard]
    n = 0
    for i, t in mine[:a.limit]:
        key = f"{i:05d}"
        if glob.glob(os.path.join(d, key + ".*age")):
            continue
        if time.time() - t0 > budget:
            break
        tmp = f"/tmp/b{a.shard}.npz"
        try:
            with open(tmp, "wb") as fh:
                fh.write(pack(extract(t)))
            seal(os.path.join(d, key + ".age"), dict(index=i, gaia_id=t["gaia_id"], bins=small(load_rows(tmp))))
        except Exception as e:
            seal(os.path.join(d, key + ".fail.age"), dict(index=i, reason=f"{type(e).__name__}: {str(e)[:200]}"))
        n += 1
        print(f"{n} of {len(mine)}", flush=True)


if __name__ == "__main__":
    main()
