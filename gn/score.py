"""Step 2: stream one shard of the source_id range through the fitted models.
Public output: row counts and per-class score histograms. The top-scoring sources are sealed."""
import heapq, json, os, sys, time
import numpy as np, joblib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import tap, walk, unpack, seal, print_sealed, SID_MAX, CLS_TAB, CLS_COL

SHARD, NSHARD = int(os.environ["SHARD"]), int(os.environ["NSHARD"])
SPLIT, SUB = int(os.environ.get("SPLIT", "1")), int(os.environ.get("SUB", "0"))   # optional sub-range of a shard
TAG = f"{SHARD}" if SPLIT == 1 else f"{SHARD}_{SUB}of{SPLIT}"
CKPT = int(os.environ.get("CKPT_PAGES", "20"))
MAXP = int(os.environ.get("MAX_PAGES", "0")) or None
KEEP = int(os.environ.get("KEEP", "5000"))
NB = 2000
M = joblib.load("models.joblib")
STEP = SID_MAX // NSHARD
lo = STEP * SHARD - 1 if SHARD else -1                              # walk takes lo < source_id < hi
hi = STEP * (SHARD + 1) if SHARD < NSHARD - 1 else 2 ** 63 - 1
if SPLIT > 1:
    sub_step = (hi - lo) // SPLIT
    lo, hi = lo + sub_step * SUB, (lo + sub_step * (SUB + 1) + 1 if SUB < SPLIT - 1 else hi)   # lo < sid < hi, no gaps
if MAXP:   # smoke test: start somewhere inside the shard
    lo = lo + (hi - lo) // 3
hist = {}      # (model, label) -> counts in NB score bins
heaps = {m: [] for m in M}
stats = {"rows": 0, "invalid": 0, "dup_rows": 0, "pages": 0, "last_sid": None}
os.makedirs("out", exist_ok=True)

def save(finished):
    summ = {"shard": SHARD, "split": SPLIT, "sub": SUB, "lo": int(lo), "hi": int(hi), "finished": bool(finished),
            "last_sid": stats["last_sid"], "label_pages": stats.get("lp"), "label_rows": stats.get("lr"),
            "pages": stats["pages"], "rows": stats["rows"], "invalid_vectors": stats["invalid"], "dup_rows": stats["dup_rows"],
            "seconds": round(time.time() - T0), "seconds_per_page": round((time.time() - T0) / max(1, stats["pages"]), 1)}
    np.savez_compressed(f"out/tmp_hist_{TAG}.npz", **{k: v for k, v in hist.items()})
    os.replace(f"out/tmp_hist_{TAG}.npz", f"out/hist_{TAG}.npz")
    open(f"out/top_{TAG}.tmp", "w").write(seal({m: sorted(h, reverse=True) for m, h in heaps.items()}))
    os.replace(f"out/top_{TAG}.tmp", f"out/top_{TAG}.sealed")
    json.dump(summ, open(f"out/summary_{TAG}.tmp", "w"))
    os.replace(f"out/summary_{TAG}.tmp", f"out/summary_{TAG}.json")   # summary last: it marks a consistent set
    return summ
seen_last = set()
T0 = time.time()

def pct(cal, s):
    return np.searchsorted(cal, s, side="right") / len(cal)

def on_rows(t):
    on_rows_inner(t)
    stats["pages"] += 1; stats["last_sid"] = int(np.max(np.asarray(t["source_id"], np.int64)))
    if stats["pages"] % CKPT == 0:
        save(False)

def on_rows_inner(t):
    sid, model, X, lab, ok = unpack(t)
    lab = np.array([LABELS.get(int(x), "NONE") for x in sid])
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
# labels for this shard: the classifier table, paged on its own (sorted single-table pages), joined locally
LABELS = {}
def on_labels(t):
    from common import dec
    for si, c in zip(t["source_id"], t[CLS_COL]):
        if c is np.ma.masked:
            continue
        L = dec(c)
        if L in ("", "--", "None"):
            continue
        LABELS.setdefault(int(si), sys.intern(L))   # first row wins if a source has several
lp, lr = walk(G, lo, hi, on_labels, log=lambda s: print(f"[{time.time() - T0:6.0f}s] shard {SHARD} labels: {s}", flush=True),
              max_pages=MAXP, table=CLS_TAB, cols=f"source_id, {CLS_COL}")
print(f"labels: {lr} rows in {lp} pages", flush=True)
stats["lp"], stats["lr"] = lp, lr
n_pages, n_rows = walk(G, lo, hi, on_rows, log=lambda s: print(f"[{time.time() - T0:6.0f}s] shard {SHARD}: {s}", flush=True), max_pages=MAXP)
summ = save(True)
print("SUMMARY", json.dumps(summ), flush=True)
