"""Injection-recovery on real ZTF light curves of eRASS1 counterparts: sinusoids (orbital-like) and dwarf-nova-like outbursts.
usage: python validate_inject.py <selected.csv> <out_dir> [n_lcs]    -> inject_results.csv, inject_summary.csv"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, ztfbatch as Z

S = pd.read_csv(sys.argv[1]); out = sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 100
rng = np.random.default_rng(12345)
S = S[S.dec > -30]
lcs, errs, _ = Z.fetch(S[["source_id", "ra", "dec"]].iloc[:400], workers=4)
pool = []
for s, l in lcs.items():
    c = Z.best_curve(l, "r")
    if c is not None and len(c["t"]) >= 100: pool.append((s, c))
pool = [pool[i] for i in rng.permutation(len(pool))[:N]]
print("light curves available for injection:", len(pool))


def outburst(t, A, rng):
    """Add DN-like outbursts: recurrence 30-150 d, duration 3-8 d, fast rise, linear decline; A mag brighter at peak."""
    dm = np.zeros_like(t); P = rng.uniform(30, 150); dur = rng.uniform(3, 8); t0 = t.min() + rng.uniform(0, P)
    ph = ((t - t0) % P)
    on = ph < dur
    dm[on] = -A * (1 - ph[on] / dur * 0.6)
    return dm


rows = []
for s, c in pool:
    t, y, e = c["t"], c["m"], c["e"]
    m0 = C.lc_metrics(t, y, e); f0 = C.lc_flags(m0)
    rows.append(dict(source_id=s, kind="none", amp=0.0, n=len(t), recovered=("periodic" in f0), flags=";".join(f0)))
    for A in (0.03, 0.05, 0.1, 0.2, 0.4):
        for rep in range(2):
            per = float(np.exp(rng.uniform(np.log(0.04), np.log(0.5))))     # 1 h - 12 h orbital-like
            ph0 = rng.uniform(0, 1)
            yy = y + A * np.sin(2 * np.pi * (t / per + ph0))
            m = C.lc_metrics(t, yy, e); fl = C.lc_flags(m)
            rows.append(dict(source_id=s, kind="periodic", amp=A, n=len(t), true_period=per, found_period=m.get("period_d"),
                             recovered=("periodic" in fl) and C.period_match(m.get("period_d"), per), flags=";".join(fl)))
    for A in (0.5, 1.0, 2.0, 3.0):
        yy = y + outburst(t, A, rng); m = C.lc_metrics(t, yy, e); fl = C.lc_flags(m)
        rows.append(dict(source_id=s, kind="outburst", amp=A, n=len(t), recovered=("outburst" in fl), flags=";".join(fl)))
R = pd.DataFrame(rows); R.to_csv(os.path.join(out, "inject_results.csv"), index=False)
Sm = R.groupby(["kind", "amp"]).agg(n=("recovered", "size"), recovered=("recovered", "sum"), frac=("recovered", "mean")).reset_index()
Sm.to_csv(os.path.join(out, "inject_summary.csv"), index=False); print(Sm.to_string())
