"""Step 2: stream one shard of the source_id range through the fitted models.
Public output: row counts and per-class score histograms. The top-scoring sources are sealed."""
import heapq, json, os, sys, time
import numpy as np, joblib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import tap, walk, unpack, seal, print_sealed, SID_MAX

SHARD, NSHARD = int(os.environ["SHARD"]), int(os.environ["NSHARD"])
MAXP = int(os.environ.get("MAX_PAGES", "0")) or None
KEEP = int(os.environ.get("KEEP", "5000"))
NB = 2000
M = joblib.load("models.joblib")
STEP = SID_MAX // NSHARD
lo = STEP * SHARD - 1 if SHARD else -1                              # walk takes lo < source_id < hi
hi = STEP * (SHARD + 1) if SHARD < NSHARD - 1 else 2 ** 63 - 1
if MAXP:   # smoke test: start somewhere inside the shard
    lo = lo + (hi - lo) // 3
hist = {}      # (model, label) -> counts in NB score bins
heaps = {m: [] for m in M}
stats = {"rows": 0, "invalid": 0, "dup_rows": 0}
seen_last = set()
T0 = time.time()

def pct(cal, s):
    return np.searchsorted(cal, s, side="right") / len(cal)

def on_rows(t):
    sid, model, X, lab, ok = unpack(t)
    key = np.char.add(np.char.add(sid.astype(str), "|"), model)
    _, first = np.unique(key, return_index=True)
    if len(first) < len(key):
        stats["dup_rows"] += len(key) - len(first)
        sel = np.sort(first); sid, model, X, lab, ok = sid[sel], model[sel], X[sel], lab[sel], ok[sel]
    stats["invalid"] += int((~ok).sum()); stats["rows"] += len(sid)
    for m in np.unique(model):
        if m not in M:
            continue
        k = (model == m) & ok
        if not k.any():
            continue
        d = M[m]; Z = (X[k][:, d["act"]] - d["mu"]) / d["sd"]
        s = 0.5 * (pct(d["cal_iso"], -d["iso"].score_samples(Z)) + pct(d["cal_nn"], d["nn"].kneighbors(Z)[0][:, -1]))
        b = np.minimum((s * NB).astype(int), NB - 1)
        for L in np.unique(lab[k]):
            h = hist.setdefault(f"{m}|{L}", np.zeros(NB, np.int64))
            np.add.at(h, b[lab[k] == L], 1)
        hp = heaps[m]
        for sc, si, L in zip(s, sid[k], lab[k]):
            if len(hp) < KEEP:
                heapq.heappush(hp, (float(sc), int(si), str(L)))
            elif sc > hp[0][0]:
                heapq.heapreplace(hp, (float(sc), int(si), str(L)))

G = tap()
n_pages, n_rows = walk(G, lo, hi, on_rows, log=lambda s: print(f"[{time.time() - T0:6.0f}s] shard {SHARD}: {s}", flush=True), max_pages=MAXP)
summ = {"shard": SHARD, "pages": n_pages, "rows": stats["rows"], "invalid_vectors": stats["invalid"], "dup_rows": stats["dup_rows"],
        "seconds": round(time.time() - T0), "seconds_per_page": round((time.time() - T0) / max(1, n_pages), 1)}
print("SUMMARY", json.dumps(summ), flush=True)
os.makedirs("out", exist_ok=True)
np.savez_compressed(f"out/hist_{SHARD}.npz", **{k: v for k, v in hist.items()})
json.dump(summ, open(f"out/summary_{SHARD}.json", "w"))
b64 = seal({m: sorted(h, reverse=True) for m, h in heaps.items()})
open(f"out/top_{SHARD}.sealed", "w").write(b64)
