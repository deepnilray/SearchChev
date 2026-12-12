# Pre-registration: how completely do Rubin's public alerts catch known periodic variables?

Author: Deepnil Ray (ORCID 0000-0001-8779-0700). Built 2026-12-12 on GitHub Actions
(https://github.com/deepnilray/SearchChev, branch rubin-prereg). No Rubin alert for any listed star was looked at
before this deposit. The rules are in FROZEN.md; the scoring code is score.py with core.py.

## What is predicted
520,966 predicted brightness events of 2,411 known periodic variables (eclipses, RR Lyrae maxima,
long-period and other extremes) in 80 sky tiles of the Rubin survey area (RA 30-150 deg, Dec -25 to +5 deg) between
2026-12-20 and 2027-02-18 UTC, from Fourier fits to ZTF DR23 light curves. 857 stars pass the
period-stability and fold-quality cut; 133,413 events of 613 stars are
qualified (timing sigma <= a quarter of the event duration, |delta m| >= 0.10 mag): ECL 121845, RR 11568. 6 stars come from the
SearchChev catalogue (doi 10.5281/zenodo.24867256). Control list: 2,400 constant stars, scored in
570,254 windows transplanted from paired variables. Timing calibration factors from a back-test on
ZTF data alone: ECL 2.68, LPV 2.68, PER 2.68, RR 2.17 (LPV and PER have too few eligible tests and take the largest factor). Footprint from ALeRCE LSST aggregates: not used
(fail).

## Files
- predictions_stars.csv: one row per variable: Gaia DR4 source_id, position, proper motion, class, period P (d),
  tref_hmjd, Fourier coefficients coef_r / coef_g (magnitude = c0 + sum_k a_k cos(2 pi k (t - tref)/P)
  + b_k sin(...), t in ZTF HMJD; core.predict_mag gives the magnitude at a Rubin MJD TAI), ZTF object id.
- predictions_events.csv.gz (gzip): one row per event: event_id, star_id, kind (faint / bright), centre t_center_tai and
  window t_lo_tai..t_hi_tai (geocentric MJD TAI), calibrated sigma_t_d, duration_d, predicted dm_r,
  expected_sign of the difference flux, qualified.
- controls.csv, control_windows.csv.gz: constant stars and the windows they are scored in.
- backtest.csv, calibration.json: the timing back-test and the per-class factors.
- build_summary.json, footprint.json: counts, tiles, and the alert-footprint aggregate used to pick tiles.
- Code: core.py and score.py (frozen), fetch_alerts.py (scoring-time adapter), build.py, merge.py,
  footprint.py, package.py, test_core.py (pytest). REVIEW.md: independent error review and fixes.
- SHA256SUMS: hashes of every file above.

## Scoring
Uncompress any .csv.gz file first (gunzip -k). After 2027-02-18: python fetch_alerts.py . CACHE; python fetch_alerts.py . CACHE --merge; python score.py . CACHE RESULTS.
Primary result: C_observed excluding LPV, with a Wilson 95 % interval, against the control chance-catch rate.
