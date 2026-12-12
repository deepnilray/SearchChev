"""For every priorart/in_*.csv: does Gaia DR4's own G light curve (bulk epoch photometry) show our period?
Writes priorart/dr4lc_<name>.csv: n_epochs, Lomb-Scargle power at our period (x0.5, x1, x2; best kept) and Baluev FAP
evaluated over the full 0.002-400 c/d band, so the FAP counts every trial frequency."""
import glob, io, os, sys, time, numpy as np, pandas as pd, requests
from astropy.timeseries import LombScargle
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "dr4_prediction")); os.chdir(os.path.join(ROOT, "dr4_prediction"))
import p2_github as P
TAPS = ["https://gaia.ari.uni-heidelberg.de/tap/sync", "https://gea.esac.esa.int/tap-server/tap/sync"]   # ARI, then ESA
def q(s):
    for k in range(6):
        U = TAPS[0] if k < 2 else TAPS[1]
        try:
            r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s), timeout=600)
            if r.ok and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
        except Exception as e: print("retry", e, flush=True)
        time.sleep(30 * (k + 1))
    raise SystemExit("TAP failed")
for f in sorted(glob.glob(os.path.join(ROOT, "priorart", "in_*.csv"))):
    T = pd.read_csv(f).drop_duplicates("source_id")
    if "dr4_source_id" in T.columns:              # DR4 search hits: the DR4 id is given (source_id is the DR3 id or, without one, the DR4 id)
        N = pd.DataFrame(dict(dr3_source_id=T.source_id, source_id=T.dr4_source_id))
    elif os.path.basename(f) == "in_dr4search.csv":   # the DR4 re-search targets are already Gaia DR4 ids (column name dr3_source_id = our id)
        N = pd.DataFrame(dict(dr3_source_id=T.source_id, source_id=T.source_id))
    else:
        N = q(f"SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(map(str, T.source_id))})")
        N = N.sort_values("angular_distance").drop_duplicates("dr3_source_id")
    E = P.to_long(P.fetch_bulk(list(N.source_id)), dict(zip(N.source_id, N.dr3_source_id)))
    out = []
    for r in T.itertuples():
        g = E[E.dr3_source_id == r.source_id]
        if len(g) < 15: out.append(dict(source_id=r.source_id, n_epochs=len(g))); continue
        t, y, dy = g.time.values, g.mag.values, g.mag_err.values; ls = LombScargle(t, y, dy); T0 = t.max() - t.min()
        best, fac = -1, None
        for k in (0.5, 1.0, 2.0):
            f0 = 1 / (r.period_d * k); fr = np.arange(0.999 * f0, 1.001 * f0, 1 / (20 * T0)); pw = ls.power(fr).max()
            if pw > best: best, fac = pw, k
        fap = ls.false_alarm_probability(best, method="baluev", minimum_frequency=0.002, maximum_frequency=400)
        out.append(dict(source_id=r.source_id, n_epochs=len(g), period_d=r.period_d, best_factor=fac, power=best, fap=fap,
                        gaia_dr4_shows_period=bool(fap < 1e-3)))
    o = f.replace("in_", "dr4lc_"); pd.DataFrame(out).to_csv(o, index=False); print(pd.DataFrame(out).to_string())
