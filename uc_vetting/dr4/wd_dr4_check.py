"""DR4 check of the 11 vetted white-dwarf candidates (run on GitHub Actions).
1. DR4 source ids (dr3_neighbourhood) and every DR4 variability table row (periods/frequencies published by DR4).
2. Gaia DR4 G-band light curve from the bulk repository; Lomb-Scargle power and Baluev FAP at the ZTF period (and x0.5, x2).
Writes dr4_tables.csv, dr4_lc.csv in this folder."""
import io, os, sys, time, numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.abspath("dr4_prediction")); os.chdir("dr4_prediction")
import p2_github as P
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from astropy.timeseries import LombScargle
U = "https://gaia.ari.uni-heidelberg.de/tap/sync"
def q(s):
    for k in range(6):
        try:
            r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s), timeout=600)
            if r.ok: return pd.read_csv(io.StringIO(r.text))
        except Exception as e: print("retry", e, flush=True)
        time.sleep(30 * (k + 1))
    return pd.DataFrame()
V = pd.read_csv("../candidates_vetted.csv"); ids = pd.read_csv("ids.csv").source_id
V = V[V.source_id.isin(ids)]
N = q(f"SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(map(str, ids))})")
N = N.sort_values("angular_distance").drop_duplicates("dr3_source_id"); d4 = ",".join(map(str, N.source_id))
rows = []
for t in ["vari_short_timescale", "vari_rotation_modulation", "vari_eclipsing_binary", "vari_compact_companion",
          "vari_classifier_result", "vari_summary"]:
    x = q(f"SELECT * FROM gaiadr4.{t} WHERE source_id IN ({d4})")
    for _, r in x.iterrows():
        keep = {c: r[c] for c in x.columns if c == "source_id" or any(k in c for k in ("period", "frequency", "best_class", "classifier_name"))}
        rows.append(dict(table=t, **keep))
pd.DataFrame(rows).to_csv("dr4_tables.csv", index=False); print(pd.DataFrame(rows).to_string()[:4000])
m = dict(zip(N.source_id, N.dr3_source_id))
E = P.to_long(P.fetch_bulk(list(N.source_id)), m)
out = []
for sid, g in E.groupby("dr3_source_id"):
    Pd = float(V.loc[V.source_id == sid, "period_min"].iloc[0]) / 1440
    t, y, dy = g.time.values, g.mag.values, g.mag_err.values; T = t.max() - t.min(); ls = LombScargle(t, y, dy)
    best, fac = -1, None
    for k in (0.5, 1.0, 2.0):
        f0 = 1 / (Pd * k); fr = np.arange(0.999 * f0, 1.001 * f0, 1 / (20 * T)); pw = ls.power(fr).max()
        if pw > best: best, fac = pw, k
    fap = ls.false_alarm_probability(best, method="baluev", minimum_frequency=0.002, maximum_frequency=400)
    out.append(dict(dr3_source_id=sid, n_epochs=len(g), ztf_period_min=Pd * 1440, best_factor=fac, power=best, fap=fap))
pd.DataFrame(out).to_csv("dr4_lc.csv", index=False); print(pd.DataFrame(out).to_string())
