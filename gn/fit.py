"""Step 1: fit the novelty models on a sample of Gaia DR4 vari_unsupervised (anonymous TAP).
Writes models.joblib (no source_ids) and prints aggregates only."""
import json, os, sys, time
import numpy as np, joblib
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import NearestNeighbors
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import tap, walk, unpack, SID_MAX

NPAGES = int(os.environ.get("FIT_PAGES", "600")); FIT_SIZE = int(os.environ.get("FIT_SIZE", "5000"))
NREF = int(os.environ.get("NREF", "300000"))
G = tap(); rng = np.random.default_rng(42)
starts = np.sort(rng.integers(0, SID_MAX, size=NPAGES, dtype=np.int64))
chunks = []
for s in starts:
    walk(G, int(s), 2 ** 63 - 1, lambda t: chunks.append(unpack(t)), max_pages=1, size=FIT_SIZE, log=lambda *_: None)
sid = np.concatenate([c[0] for c in chunks]); model = np.concatenate([c[1] for c in chunks])
X = np.concatenate([c[2] for c in chunks]); ok = np.concatenate([c[4] for c in chunks])
_, first = np.unique(np.char.add(np.char.add(sid.astype(str), "|"), model), return_index=True)
keep = np.zeros(len(sid), bool); keep[first] = True; keep &= ok
sid, model, X = sid[keep], model[keep], X[keep]
print("fit sample rows", len(sid), "models", dict(zip(*np.unique(model, return_counts=True))), flush=True)
out = {}
for m in np.unique(model):
    Xm = X[model == m]
    act = np.where(Xm.std(0) > 1e-3)[0]
    mu, sd = Xm[:, act].mean(0), Xm[:, act].std(0)
    Z = (Xm[:, act] - mu) / sd
    idx = rng.permutation(len(Z)); half = len(Z) // 2
    fit_i, cal_i = idx[:half], idx[half:]
    iso = IsolationForest(n_estimators=300, random_state=0, n_jobs=-1).fit(Z[fit_i])
    ref = Z[fit_i][rng.permutation(len(fit_i))[:NREF]]
    nn = NearestNeighbors(n_neighbors=20, algorithm="brute", n_jobs=-1).fit(ref)
    cal = Z[cal_i]
    s_iso = np.sort(-iso.score_samples(cal)); s_nn = np.sort(nn.kneighbors(cal)[0][:, -1])
    t0 = time.time(); _ = nn.kneighbors(cal[:20000]); kt = (time.time() - t0) / 20000
    print(m, "kNN method", nn._fit_method, f"{kt * 1e6:.1f} us per query", flush=True)
    out[m] = {"act": act, "mu": mu, "sd": sd, "iso": iso, "nn": nn, "cal_iso": s_iso, "cal_nn": s_nn}
    print(m, "rows", len(Z), "active dims", len(act), "ref", len(ref), "calibration rows", len(cal), flush=True)
joblib.dump(out, "models.joblib", compress=3)
print("saved models", os.path.getsize("models.joblib"), "bytes", flush=True)
