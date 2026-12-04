"""vet_lc.py - per-light-curve period check for the 38 uc_wd.py candidates.

Every ZTF DR23 light curve within 1.5" (IRSA HATS archive on S3; each band/field/CCD-quadrant separately) gets a
Lomb-Scargle periodogram over 0.05-500 cycles/day. For each light curve we record the power at the candidate frequency f0
(and at f0/2, 2*f0) and its log10 FAP (Baluev, trials over the 24-480 c/d search band), whether that family is the top
peak in the band, and the strongest peak overall (to catch |f - n| daily aliases of a slower signal).
usage: python vet_lc.py cands.csv outdir
"""
import sys, os, json, math, pickle
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.timeseries import LombScargle
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import followup  # copy of dr4-engine followup.py (HATS reader)


def analyse(lc, f0):
    t, m, e = lc["t"], lc["m"], lc["e"]
    n = len(t)
    if n < 40:
        return None
    T = t.max() - t.min()
    ls = LombScargle(t, m, e)
    df = 1.0 / (5 * T)
    tol = max(3.0 / T, 2e-4)

    def scan(lo, hi):                       # chunked 'fast' periodogram: (f, p) of the strongest peak
        bf, bp = lo, -1.0
        step = 2e5 * df
        a = lo
        while a < hi:
            b = min(a + step, hi)
            fr = np.arange(a, b, df)
            if len(fr) > 10:
                pw = ls.power(fr, method="fast")
                j = int(np.argmax(pw))
                if pw[j] > bp:
                    bf, bp = float(fr[j]), float(pw[j])
            a = b
        return bf, bp
    best = {}
    for k in (0.5, 1.0, 2.0):
        fr = np.arange(k * f0 - tol, k * f0 + tol, df / 2)
        pw = ls.power(fr)
        j = int(np.argmax(pw))
        fap = float(ls.false_alarm_probability(pw[j], minimum_frequency=24, maximum_frequency=480, method="baluev"))
        best[k] = (float(pw[j]), math.log10(max(fap, 1e-300)), float(fr[j]))
    kbest = min(best, key=lambda k: best[k][1])
    fb, pb = scan(24, 480)
    top = any(abs(fb - k * f0) < tol for k in best) or pb <= max(v[0] for v in best.values()) + 1e-6
    fl, pl = scan(0.05, 24)
    fall, pall = (fl, pl) if pl > pb else (fb, pb)
    d = fall - f0
    p_f0 = best[1.0][0]
    alias_of_slow = bool(abs(d - round(d)) < tol and round(d) != 0 and pall > p_f0)
    return dict(band=lc["band"], field=int(lc["field"]), rcid=int(lc["rcid"]), n=n, T=round(T, 1),
                med=float(np.median(m)), amp=float(np.percentile(m, 95) - np.percentile(m, 5)),
                k=kbest, power=round(best[kbest][0], 4), logfap=round(best[kbest][1], 2), f_meas=best[kbest][2],
                top_in_band=bool(top), f_top_band=round(fb, 5), f_top_all=round(fall, 5), p_top_all=round(pall, 4),
                alias_of_slow=bool(alias_of_slow))


def one(r):
    f0 = 1440.0 / r.period_min
    for k in range(3):
        try:
            lcs = followup.ztf(r.ra, r.dec, rad=1.5); break
        except Exception as ex:
            lcs = None; err = str(ex)
    if lcs is None:
        return r.source_id, [], [], err
    res = [a for a in (analyse(l, f0) for l in lcs if l["band"] in "gri") if a]
    return r.source_id, res, lcs, None


if __name__ == "__main__":
    C = pd.read_csv(sys.argv[1]); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
    rows, store = [], {}
    with ThreadPoolExecutor(1) as ex:
        for sid, res, lcs, err in ex.map(one, C.itertuples()):
            store[sid] = lcs
            for a in res:
                rows.append(dict(source_id=sid, **a))
            print(sid, len(res), err, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "lc_checks.csv"), index=False)
    pickle.dump(store, open(os.path.join(out, "lcs.pkl"), "wb"))
