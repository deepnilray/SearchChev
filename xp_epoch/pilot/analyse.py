"""Pilot stage 3 (one runner): empirical noise model from constant stars, Be-star recovery with flat G, false-alarm
rate on matched constant stars, injection completeness. All numbers in out/pilot_report.json come from this script.
Noise model: for each target, the 200 nearest constant stars of the other half (split by key) in
(G/0.5, BP-RP/0.25, crowding/0.1); robust z = (log R - median) / (1.4826 MAD) per window, same for the shape statistic.
Second pilot (13 Dec 2026): spectra are first corrected for the instrument state (field of view, CCD row and across-scan
position; common.detrend), and each window has two statistics, the robust scatter R and the
time-trend statistic T (common.trend_stat); a window's z is the larger of the two.
Detection thresholds (fixed before any result was seen, 12 Dec 2026, kept for the second pilot): Halpha window z > 5,
shape z > 5, any window z > 6 (116 windows). A star is a spectral variable if any of the three fires.
Pilot pass criteria (fixed 12 Dec 2026, before results): false-alarm rate on matched constants <= 1%,
injection completeness >= 50% at line flux = 1 continuum sample, and at least 10% of flat-G Be stars recovered."""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from common import NS, WINDOWS

ZH, ZS, ZA, KNN = 5.0, 5.0, 6.0, 200
OUT = sys.argv[1] if len(sys.argv) > 1 else "out"; os.makedirs(OUT, exist_ok=True)
S = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("work/shard*/stats.parquet"))], ignore_index=True)
I = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("work/shard*/inject.parquet"))], ignore_index=True)
P = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("work/shard*/ratio.parquet"))], ignore_index=True)
logs = [json.load(open(f)) for f in sorted(glob.glob("work/shard*/shard_log.json"))]
rep = {"shards": logs, "n": S.role.value_counts().to_dict()}
S["half"] = S.key.map(lambda k: int(k[-1], 16) % 2)
R = np.log(np.vstack(S.R.to_numpy()).astype(float))               # (n, 116)
TT = np.log1p(np.vstack(S["T"].to_numpy()).astype(float))         # (n, 116)
LS = np.log(S.shape75.to_numpy(float)); LF = np.log(S.flux_R.to_numpy(float))
X = np.c_[S.G / 0.5, S.bp_rp / 0.25, S.crowd / 0.1]
const = S.role.isin(["pool", "matched"]).to_numpy()

def ref_stats(half):
    """noise reference built from constants of one half."""
    idx = np.nonzero(const & (S.half.to_numpy() == half))[0]
    return idx, cKDTree(X[idx])

def zscores(Xq, Rq, Tq, LSq, LFq, other_half):
    idx, tree = REF[other_half]
    _, nn = tree.query(Xq, k=min(KNN, len(idx)))
    nn = idx[np.atleast_2d(nn)]
    def z(v, ref):
        med = np.nanmedian(ref, axis=1); mad = 1.4826 * np.nanmedian(np.abs(ref - med[:, None]), axis=1)
        return (v - med) / mad
    zr = np.stack([np.fmax(z(Rq[:, w], R[nn, w]), z(Tq[:, w], TT[nn, w])) for w in range(Rq.shape[1])], axis=1)
    return zr, z(LSq, LS[nn]), z(LFq, LF[nn]), nn

REF = {h: ref_stats(h) for h in (0, 1)}
oth = 1 - S.half.to_numpy()
Z = np.full_like(R, np.nan); ZSH = np.full(len(S), np.nan); ZF = np.full(len(S), np.nan)
for h in (0, 1):
    sel = oth == h
    zr, zs, zf, _ = zscores(X[sel], R[sel], TT[sel], LS[sel], LF[sel], h)
    Z[sel], ZSH[sel], ZF[sel] = zr, zs, zf

# H-alpha sample: the RP sample where known Be stars exceed their matched constants most (local excess over a 7-sample
# running median). Found separately on each half of the Be stars and applied to stars of the other half (not circular).
def find_ha(rows):
    prof = np.nanmedian(np.vstack(rows.ratio.to_numpy()).astype(float), axis=0)
    exc = prof - pd.Series(prof).rolling(7, center=True, min_periods=1).median().to_numpy()
    return int(NS + np.nanargmax(exc[NS:NS + 30])), exc
HA = {}
for h in (0, 1):
    HA[h], exc = find_ha(P[P.be_half == h])
    rep[f"halpha_sample_from_be_half{h}"] = HA[h]
    rep[f"halpha_excess_rp0_29_half{h}"] = [round(float(v), 4) for v in exc[NS:NS + 30]]
ha_all, _ = find_ha(P); rep["halpha_sample_all"] = ha_all
def ha_windows(k): return [i for i, (a, b) in enumerate(WINDOWS) if a <= k < b]
HW = {h: ha_windows(HA[h]) for h in (0, 1)}
half = S.half.to_numpy()
S["z_ha"] = [np.nanmax(Z[i, HW[1 - half[i]]]) for i in range(len(S))]
S["z_shape"] = ZSH; S["z_any"] = np.nanmax(Z, axis=1); S["z_flux"] = ZF
S["win_any"] = np.nanargmax(np.where(np.isfinite(Z), Z, -np.inf), axis=1)
S["det"] = (S.z_ha > ZH) | (S.z_shape > ZS) | (S.z_any > ZA)
S["flatG"] = ~S.variable
S["flatG_xp"] = S.flatG & (S.z_flux < 3)

def frac(m):
    m = np.asarray(m, bool); return dict(n=int(m.size), k=int(m.sum()), frac=round(float(m.mean()), 4) if m.size else None)
be, mt, pl = S[S.role == "be"], S[S.role == "matched"], S[S.role == "pool"]
for name, d in [("be_all", be), ("be_flatG", be[be.flatG]), ("be_flatG_xpflat", be[be.flatG_xp]), ("be_variableG", be[~be.flatG])]:
    rep[name] = {"det": frac(d.det), "halpha": frac(d.z_ha > ZH), "shape": frac(d.z_shape > ZS), "any": frac(d.z_any > ZA)}
for name, d in [("far_matched", mt), ("far_pool", pl), ("far_matched_xpflat", mt[mt.z_flux < 3])]:
    rep[name] = {"det": frac(d.det), "halpha": frac(d.z_ha > ZH), "shape": frac(d.z_shape > ZS), "any": frac(d.z_any > ZA)}

# injection completeness at the injection centre nearest the H-alpha sample (and every centre, for the frozen plan)
I = I.merge(S[["key", "G", "bp_rp", "crowd", "half"]], on="key")
Ri = [np.log(np.asarray(x, float)) for x in I.R]; Ti = [np.log1p(np.asarray(x, float)) for x in I["T"]]; Wi = [np.asarray(x, int) for x in I.win]   # 1-3 windows per centre
Xi = np.c_[I.G / 0.5, I.bp_rp / 0.25, I.crowd / 0.1]
zi = np.full(len(I), np.nan); zsi = np.full(len(I), np.nan)
for h in (0, 1):
    sel = (1 - I.half.to_numpy()) == h
    if not sel.any(): continue
    idx, tree = REF[h]
    _, nn = tree.query(Xi[sel], k=min(KNN, len(idx))); nn = idx[np.atleast_2d(nn)]
    rows = np.nonzero(sel)[0]
    for j, r in enumerate(rows):
        hw = set(ha_windows(ha_all))
        det = False
        for c, w in enumerate(Wi[r]):
            zc = -np.inf
            for ref, v in ((R[nn[j], w], Ri[r][c]), (TT[nn[j], w], Ti[r][c])):
                med = np.nanmedian(ref); mad = 1.4826 * np.nanmedian(np.abs(ref - med))
                zc = np.fmax(zc, (v - med) / mad)
            det |= bool(zc > (ZH if w in hw else ZA))
        zi[r] = float(det)
        ref = LS[nn[j]]; med = np.nanmedian(ref); zsi[r] = (np.log(I.shape75.iloc[r]) - med) / (1.4826 * np.nanmedian(np.abs(ref - med)))
I["line_det"], I["z_shape"] = zi, zsi
I["det"] = (I.line_det > 0) | (I.z_shape > ZS)     # same rule as for real stars, with H-alpha at the all-Be sample
comp = I.groupby(["k0", "amp"]).det.mean().unstack().round(3)
k0h = int(min(I.k0.unique(), key=lambda k: abs(k - ha_all)))
rep["injection_k0_used"] = k0h
rep["completeness_at_halpha"] = {str(a): float(v) for a, v in comp.loc[k0h].items()}
rep["completeness_all_k0"] = {str(k): {str(a): float(v) for a, v in r.items()} for k, r in comp.iterrows()}

far = rep["far_matched"]["det"]["frac"]; c1 = rep["completeness_at_halpha"].get("1.0"); bef = rep["be_flatG"]["det"]["frac"]
rep["pass"] = {"far_le_1pct": far is not None and far <= 0.01, "completeness_ge_50pct_at_amp1": c1 is not None and c1 >= 0.5,
               "be_flatG_recovery_ge_10pct": bef is not None and bef >= 0.10}
rep["pilot_passes"] = all(rep["pass"].values())
json.dump(rep, open(f"{OUT}/pilot_report.json", "w"), indent=1, default=float)
os.makedirs(f"{OUT}/sealed", exist_ok=True)
flag = S[S.det][["key", "role", "z_ha", "z_shape", "z_any", "win_any", "flatG", "z_flux"]].round(2)
flag.to_csv(f"{OUT}/sealed/flagged.csv", index=False)     # sealed by the workflow before it is committed
print(json.dumps({k: rep[k] for k in ["n", "halpha_sample_all", "halpha_sample_from_be_half0", "halpha_sample_from_be_half1", "be_flatG", "far_matched", "completeness_at_halpha", "pass", "pilot_passes"]}, indent=1, default=float))
