"""Frozen P2 implementation (amendment of 29 Nov 2026, before Gaia DR4). For each star with DR4 G-band epoch photometry:
keep epochs with no rejection/variability flag set (rejected_by_photometry == False, rejected_by_variability == False when
present), require >= 20 epochs, run astropy LombScargle (float64 times, magnitude errors as weights, standard normalisation,
nterms=1, fit_mean=True), evaluate power on a grid within +-1% of each of f_ZTF/2, f_ZTF, 2 f_ZTF with step 1/(10 T) where
T is the DR4 time span, take the maximum power, and report its false-alarm probability with method='baluev' (single-frequency
bound evaluated over the full 0.002-20 d^-1 range, i.e. the FAP that would apply to a blind search; conservative).
usage: python dr4_lc_periods.py epochs.csv periods.csv out.csv
  epochs.csv : dr3_source_id, time (BJD-2455197.5), mag, mag_err, [rejected_by_photometry], [rejected_by_variability] (G band only)
  periods.csv: dr3_source_id, ztf_period_d   (candidates: prediction_candidates.csv; controls: paired_ztf_period_d)
writes out.csv: dr3_source_id, n_epochs, fap_at_ztf_period, best_factor"""
import sys, numpy as np, pandas as pd
from astropy.timeseries import LombScargle
E = pd.read_csv(sys.argv[1]); P = pd.read_csv(sys.argv[2]).set_index('dr3_source_id').ztf_period_d
for c in ('rejected_by_photometry', 'rejected_by_variability'):
    if c in E: E = E[~E[c].astype(bool)]
rows = []
for sid, g in E.groupby('dr3_source_id'):
    if sid not in P.index or len(g) < 20: continue
    t, y, dy = g.time.values.astype(float), g.mag.values, g.mag_err.values; T = t.max() - t.min()
    ls = LombScargle(t, y, dy); best, fac = -1.0, None
    for k in (0.5, 1.0, 2.0):
        f0 = 1.0 / (P[sid] * k); fr = np.arange(0.99 * f0, 1.01 * f0, 1.0 / (10 * T))
        pw = ls.power(fr).max()
        if pw > best: best, fac = pw, k
    fap = ls.false_alarm_probability(best, method='baluev', minimum_frequency=0.002, maximum_frequency=20)
    rows.append(dict(dr3_source_id=sid, n_epochs=len(g), fap_at_ztf_period=fap, best_factor=fac))
pd.DataFrame(rows).to_csv(sys.argv[3], index=False); print(len(rows))
