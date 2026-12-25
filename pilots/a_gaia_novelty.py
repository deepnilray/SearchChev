"""Pilot A: novelty detection on Gaia DR4 vari_unsupervised latent coordinates. Aggregate output only."""
import json, re, sys
import numpy as np
from astroquery.gaia import Gaia
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import NearestNeighbors

Gaia.ROW_LIMIT = -1

def q(adql):
    return Gaia.launch_job_async(adql).get_results()

# find the supervised classifier table and its best-class column
tabs = q("SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.vari_class%'")
names = [str(t) for t in tabs["table_name"]]
print("classifier tables:", names, flush=True)
cls_tab, cls_col = None, None
for t in names:
    cols = [str(c) for c in q(f"SELECT column_name FROM tap_schema.columns WHERE table_name = '{t}'")["column_name"]]
    cand = [c for c in cols if "best_class" in c and "score" not in c]
    if cand and "source_id" in cols:
        cls_tab, cls_col = t, cand[0]
        break
print("using", cls_tab, cls_col, flush=True)
if cls_tab is None:
    sys.exit("no supervised classifier table found; gate cannot be evaluated")
cls_cols = [str(c) for c in q(f"SELECT column_name FROM tap_schema.columns WHERE table_name = '{cls_tab}'")["column_name"]]

# 20 windows spread over the source_id range (max ~6.9e18)
rng = np.random.default_rng(42)
starts = np.sort(rng.integers(0, 6_800_000_000_000_000_000, size=20, dtype=np.int64))
width = 10**16
rows = []
for s in starts:
    s = int(s)
    join = f"LEFT OUTER JOIN {cls_tab} AS c ON c.source_id = u.source_id" if cls_tab else ""
    sel = f", c.{cls_col} AS cls" if cls_tab else ""
    try:
        r = q(f"SELECT u.source_id, u.model_name, u.latent_coordinates{sel} FROM gaiadr4.vari_unsupervised AS u {join} "
              f"WHERE u.source_id BETWEEN {s} AND {s + width}")
        rows.append(r)
        print("window", s, "rows", len(r), flush=True)
    except Exception as e:
        print("window", s, "FAILED", repr(e)[:300], flush=True)

from astropy.table import vstack
t = vstack(rows)
from astropy.table import unique
t = unique(t, keys=["source_id", "model_name"], keep="first")
print("total rows", len(t), flush=True)

def parse(v):
    if isinstance(v, (list, tuple, np.ndarray)):
        return np.asarray(v, float)
    return np.array([float(x) for x in re.findall(r"[-+0-9.eE]+", str(v))])

model_all = np.array([str(m) for m in t["model_name"]])
lab_all = np.array([str(c) if str(c) not in ("--", "", "None") else "NONE" for c in t["cls"]])
vecs = [parse(v) for v in t["latent_coordinates"]]
okrow = np.array([len(v) == 18 and np.isfinite(v).all() for v in vecs])
print("rows with valid 18-d latent vectors:", int(okrow.sum()), "of", len(okrow), flush=True)
X = np.vstack([v for v, k in zip(vecs, okrow) if k])
model = model_all[okrow]; labels = lab_all[okrow]

score = np.zeros(len(X))
for m in np.unique(model):
    k = model == m
    Xm = X[k]
    Xm = Xm[:, Xm.std(axis=0) > 1e-3]  # drop inactive dimensions
    Xm = (Xm - Xm.mean(0)) / Xm.std(0)
    iso = -IsolationForest(n_estimators=300, random_state=0).fit(Xm).score_samples(Xm)
    d = NearestNeighbors(n_neighbors=21).fit(Xm).kneighbors(Xm)[0][:, -1]
    r1 = iso.argsort().argsort() / len(iso)
    r2 = d.argsort().argsort() / len(d)
    score[k] = (r1 + r2) / 2
    print(m, "n", k.sum(), "active dims", Xm.shape[1], flush=True)

top = score >= np.quantile(score, 0.99)
lab = labels != "NONE"
classes, counts = np.unique(labels[lab], return_counts=True)
share = dict(zip(classes, counts / lab.sum()))
rare = [c for c, f in share.items() if f < 0.005]

def enrichment(lbl):
    base = np.isin(lbl[lab], rare).mean()
    topf = np.isin(lbl[lab & top], rare).mean() if (lab & top).sum() else 0
    return topf / base if base else float("nan")

real = enrichment(labels)
idx = np.where(lab)[0]
ctrls = []
for _ in range(200):
    shuf = labels.copy(); shuf[idx] = rng.permutation(labels[idx]); ctrls.append(enrichment(shuf))
ctrl95 = float(np.nanpercentile(ctrls, 95))
n_rare_top = int(np.isin(labels[lab & top], rare).sum())
mix = {c: int((labels[top] == c).sum()) for c in np.unique(labels[top])}
res = {"n": int(len(X)), "labelled": int(lab.sum()), "rare_classes": rare,
       "rare_enrichment_top1pct": real, "shuffled_control_p95": ctrl95, "n_rare_in_top": n_rare_top,
       "underpowered": n_rare_top < 10,
       "top1pct_class_mix": dict(sorted(mix.items(), key=lambda x: -x[1])[:25]),
       "top1pct_unlabelled_share": float((~lab[top]).mean()),
       "PASS": bool(real >= 3 and ctrl95 < 1.5 and n_rare_top >= 10)}
print("RESULT_A", json.dumps(res, default=float, indent=1))
