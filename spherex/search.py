"""Extract and score one shard of the 456 search stars. Everything per star is
encrypted to the owner's age key; the log carries counts only.

usage: python search.py --shard I --nshard 4 --out RESULTS_WORKTREE [--push]
       python search.py --check RESULTS_WORKTREE
"""
import argparse, base64, glob, json, os, sys, time, warnings, logging
import numpy as np
import pyrage

import detect, store
from calibrate import sha
from extract import extract, read_list, pack

RECIPIENT = "age1ca59zanekp2xce084wute32r3la3lh2dt92ah4zfsvmx2w53y9jqh6yxqu"
HERE = os.path.dirname(os.path.abspath(__file__))


def check(out):
    """Refuse unless calibration passed with exactly this code and library."""
    path = os.path.join(out, "frozen.json")
    if not os.path.exists(path):
        sys.exit("refusing: no frozen.json")
    f = json.load(open(path))
    if f.get("passed") is not True:
        sys.exit("refusing: holdout calibration did not pass")
    if f["detect_sha256"] != sha(os.path.join(HERE, "detect.py")):
        sys.exit("refusing: detect.py changed after calibration")
    if f["templates_sha256"] != sha(os.path.join(out, "templates.npz")):
        sys.exit("refusing: template library changed after calibration")
    return f


def seal(path, obj):
    data = pyrage.encrypt(json.dumps(obj).encode(),
                          [pyrage.x25519.Recipient.from_str(RECIPIENT)])
    with open(path, "wb") as f:
        f.write(data)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--shard", type=int)
    a.add_argument("--nshard", type=int, default=4)
    a.add_argument("--out")
    a.add_argument("--push", action="store_true")
    a.add_argument("--check")
    a = a.parse_args()
    if a.check:
        check(a.check)
        print("calibration passed and hashes match")
        return
    frozen = check(a.out)
    warnings.filterwarnings("ignore")
    logging.disable(50)
    lib = detect.Library.load(os.path.join(a.out, "templates.npz"))
    d = os.path.join(a.out, "search", f"shard{a.shard}")
    os.makedirs(d, exist_ok=True)
    mine = list(enumerate(read_list("search")))[a.shard::a.nshard]
    budget = float(os.environ.get("BUDGET_MIN", "300")) * 60
    t0 = last = time.time()
    done = failed = skipped = 0
    msg = lambda: f"search shard {a.shard}: {done} done, {failed} failed"
    for i, t in mine:
        key = f"{i:04d}"
        if glob.glob(os.path.join(a.out, "search", "*", key + ".age")):
            skipped += 1
            continue
        if time.time() - t0 > budget:
            break
        try:
            r = extract(t)
            res = detect.analyse_star(r["rows"], lib)
            res["detected"] = detect.detected(res, frozen["thresholds"])
            seal(os.path.join(d, key + ".age"),
                 dict(index=i, star=t, result=res, npz=base64.b64encode(pack(r)).decode()))
            if os.path.exists(os.path.join(d, key + ".fail.age")):
                os.remove(os.path.join(d, key + ".fail.age"))
            done += 1
        except Exception as e:
            # the reason may name the star or its position, so it is encrypted too
            seal(os.path.join(d, key + ".fail.age"),
                 dict(index=i, star=t, reason=f"{type(e).__name__}: {str(e)[:300]}"))
            failed += 1
        print(f"{done + failed + skipped} of {len(mine)}", flush=True)
        if a.push and time.time() - last > 1200:
            store.push(a.out, msg())
            last = time.time()
    if a.push:
        store.push(a.out, msg())
    print(f"{msg()}, {skipped} already done, {len(mine) - done - failed - skipped} not reached")
    if failed > 0.1 * len(mine):
        sys.exit("more than 10 percent of this shard failed")


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except BaseException as e:      # never print a traceback: it can carry star data
        sys.exit(f"search failed: {type(e).__name__}")
