"""comb.py - |f - n| alias test. For every light curve that detects the candidate (log FAP < -3), the Lomb-Scargle power is
evaluated on the whole comb f0 + n (n = -floor(f0) .. 480-f0, each +-3/T), i.e. every frequency that ZTF's nightly
sampling cannot tell apart from f0. If a comb member other than f0 has more power, f0 is only an alias.
usage: python comb.py candidates_raw.csv lc_checks.csv lcs.pkl [lcs.pkl ...] > comb.csv"""
import sys, pickle, math
import numpy as np, pandas as pd
from astropy.timeseries import LombScargle
C = pd.read_csv(sys.argv[1]); L = pd.read_csv(sys.argv[2])
store = {}
for p in sys.argv[3:]:
    store.update(pickle.load(open(p, "rb")))
rows = []
for c in C.itertuples():
    f0 = 1440 / c.period_min
    for r in L[(L.source_id == c.source_id) & (L.logfap < -3)].itertuples():
        lc = [x for x in store[c.source_id] if x["band"] == r.band and x["field"] == r.field and x["rcid"] == r.rcid][0]
        t, m, e = lc["t"], lc["m"], lc["e"]; T = t.max() - t.min(); tol = max(3 / T, 2e-4)
        ls = LombScargle(t, m, e)
        fc = r.f_meas                                    # family member actually detected (f0, f0/2 or 2f0)
        best = (0, -1, fc)
        for n in range(-int(math.floor(fc - 0.02)), int(480 - fc) + 1):
            fr = np.arange(fc + n - tol, fc + n + tol, 1 / (10 * T)); fr = fr[fr > 0.01]
            if not len(fr):
                continue
            pw = ls.power(fr); j = int(np.argmax(pw))
            if n == 0:
                p0 = float(pw[j])
            if pw[j] > best[1]:
                best = (n, float(pw[j]), float(fr[j]))
        rows.append(dict(source_id=c.source_id, band=r.band, field=r.field, rcid=r.rcid, f_det=round(fc, 4), p_det=round(p0, 4),
                         comb_best_n=best[0], comb_best_f=round(best[2], 4), comb_best_p=round(best[1], 4),
                         ratio=round(best[1] / p0, 3)))
pd.DataFrame(rows).to_csv(sys.stdout, index=False)
