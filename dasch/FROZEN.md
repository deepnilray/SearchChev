# Frozen thresholds (committed before any full-sky run)

**Version 2, 11 Dec 2026.** v1 (5 Dec) used the binned trend rule, which recovered almost no slow trends. v2 replaces only the
TREND class (below), adds the Gaia and VSX fallbacks and output sealing; every other number is unchanged from v1.
frozen_code_sha: c0d4a444bec0dc93 (sha256 of analysis.py + run_shard.py + catalogs.py + dasch_api.py + dasch_series.py, first 16 hex; `worker.py` refuses
any full run whose code hash is not listed here as frozen_code_sha or a later deviation_code_sha).

Everything below is fixed before the full run. Test-field tuning ends with this commit; changing any number afterwards
requires a new version of this file and a re-run of the injection-recovery test. `tests/test_core.py` checks that the code constants match this file.

## Data
- DASCH DR7 public API (querycat / lightcurve / queryexps). Reference catalogue: APASS (DASCH photometry is on the blue
  photographic system calibrated to APASS B, `magcal_magdep`).
- Targets: Gaia DR4 (ARI TAP, `gaiadr4.gaia_source`; when ARI fails, the same columns read from the Gaia DR4 bulk GaiaSource files) stars with 9.0 <= G <= 14.5 inside one nside=64 nested HEALPix pixel (about 0.84 deg2);
  matched to the DASCH APASS source within 3.0 arcsec after proper-motion propagation (Gaia epoch 2017.5 to 2000.0).
- Pixels with more than 6000 targets are randomly subsampled to 6000 (flagged `subsample_fraction` in `field_summary.json`).

## Standard rejections (per detection)
- Non-detections (gsc_bin_index = 0 and sextractor_number = 0) and non-finite `magcal_magdep`.
- AFLAG_BAD = 24166336 (bits 7, 8, 9, 10, 11, 12, 13, 14, 16, 21, 22, 23, 25 counted from 1: high background, bad plate quality,
  multiple exposure, uncertain date, large iso rms, large local smooth rms, close to limiting, bin drad unknown, case B/C/BC blend, Pickering wedge).
- BFLAG_BAD = 537920766 (blended, saturated pixel, image boundary, incomplete aperture/isophotal data, memory overflow, PSF saturated,
  too bright to calibrate, uncertain plate date).
- `reject_flag` (local bin) not zero; trailed images (ellipticity > 0.6).
- LIMMAG_MARGIN = 0.5 (magnitude within 0.5 mag of the local limiting magnitude).
- Meteor-camera series (plate scale >= 900 arcsec/mm, from the daschlab series table). Series missing from that table (rh, rl, ro, ...) are kept.
- Years outside 1875-1995, magnitudes outside 3-22; one detection per plate key (series, plate, mosaic, solution).
- MIN_CLEAN = 60 clean detections per star. MIN_SERIES_PTS = 10 (a series counts as present with 10 clean points).

## Field calibration (per pixel)
- Differential plate zero points: median residual of all stars on each (plate, magnitude group) with at least 6 stars, subtracted (2 iterations).
- Noise floor: per (series, magnitude bin) robust sigma of the comparison stars' residuals (floor 0.03 mag).
- All z-scores: (value - median)/MAD-sigma of the same-magnitude comparison stars of the same pixel (bins of 0.5 mag in the median DASCH magnitude;
  bins with fewer than 30 stars are merged with neighbours).

## Candidate rule (any class suffices; always also requires n_clean >= MIN_CLEAN, at least two series with >= 10 points)
- Z_CAND = 5.0 sigma against the comparison stars.
- TREND (fade or brighten), v2 rule `TREND_METHOD = w_t_rate_jk`. A noise-weighted straight line through all clean points
  (weights 1/sigma^2 from the per-(series, magnitude bin) noise floor, DEFAULT_SIG = 0.15 mag where that is unknown; Huber
  down-weighting with HUBER_C = 2.0; slope error cluster-robust over TREND_CLUSTER_YR = 2.0 yr time clusters). All four must hold:
  |z| > Z_CAND on the slope's t-value (slope/error) against the same-magnitude comparison stars;
  |slope| > TREND_MIN_RATE = 0.2 mag per century; |slope/error| > TREND_T_MIN = 3.0;
  leave-one-series-out: at least 2 refits, and every refit (each series with >= 10 points left out in turn) keeps the sign with
  t >= JK_T_MIN = 3.0 (TREND_MIN_CHANGE = 0.3 mag belongs to the v1 rule and is kept only for the comparison column in the injection test).
- LEVEL_VS_MODERN: |z| > Z_CAND on the colour-corrected residual of (median 1975-1992 level minus APASS stdmag) (robust quadratic in Gaia BP-RP fitted over the pixel's stars, then z against same-magnitude comparators), |residual| > LEVEL_MIN_DIFF = 0.4 mag, at least 8 points in 1975-1992.
- EPISODE (dim or bright): a run of EP_MIN_RUN = 4 consecutive plates, each more than EP_MIN_OFF = 0.5 mag from the star's median on the same side,
  spanning at least 2 plate series, with noise-weighted mean-shift significance > Z_CAND.
- AMPLITUDE: |z_sigma| > Z_CAND on the robust scatter, 95th-5th percentile range > AMP_MIN = 0.5 mag, and scatter above twice the noise floor in at least MIN_SERIES_SUPPORT = 2 series.
- Excluded from `candidates_raw.csv`: any other Gaia G < g+1.5 source within 30 arcsec (neighbour), and any VSX entry within 5 arcsec
  (written to `known_variables.csv`, used as positive control).

## Outputs per pixel
`candidates_raw.csv` (before any prior-art check), `known_variables.csv`, `metrics.csv.gz` (all stars), `calibration_table.csv`, `field_summary.json`, and the candidate light curves packed into `lc.tar`.
Everything except the JSON summaries and `calibration_table.csv` is encrypted with `seal.py` (age) before it is pushed to `dasch-results`; the full run writes under `full/pixels/<pix>`.
VSX lookups use the CfA VizieR mirror and fall back to the IDIA mirror; an error page is never read as an empty field.

## Cross-match quality (added before the full run, after the first test fields)
- A target is dropped if two Gaia stars match the same APASS source, or if the APASS stdmag differs by more than 1.2 mag from the blue magnitude
  expected from Gaia G and BP-RP (wrong source). APASS cone radius adapts to stellar density (120-1000 arcsec).
- Known variables (VSX within 5 arcsec) are always kept when a crowded pixel is subsampled (cap 6000 targets).

## How v2 was chosen (injection test, run 48756556268, 11 Dec 2026; `tests/inject_48756556268.json` on dasch-results)
The selection rule was written in LOG.md before the run: among the rules other than `w_t_rate_none`, keep those whose any-class
false-alarm rate on un-injected dev-pixel stars (VSX-known excluded) is <= 0.005, take the highest mean trend recovery over 0.3, 0.4
and 0.6 mag per century (fade and brighten), and require the holdout false-alarm rate <= 0.005. Dev pixels 1216, 14649, 28823,
28865 (1581 stars); holdout pixels 16384, 26356, 33000 (376 stars), scored only.

| rule | dev FA | dev 0.3 / 0.4 / 0.6 / 1.2 | holdout FA | holdout 0.3 / 0.4 / 0.6 / 1.2 |
|---|---|---|---|---|
| binned (v1) | 0.0036 | 0.013 / 0.054 / 0.124 / 0.341 | 0.0028 | 0.102 / 0.273 / 0.466 / 0.753 |
| w_t_rate_w | 0.0043 | 0.070 / 0.127 / 0.252 / 0.564 | 0.0028 | 0.421 / 0.575 / 0.768 / 0.934 |
| **w_t_rate_jk (v2)** | 0.0036 | 0.082 / 0.139 / 0.270 / 0.650 | 0.0028 | 0.433 / 0.593 / 0.792 / 0.960 |
| w_t_rate_none (not eligible) | 0.0058 | 0.107 / 0.169 / 0.329 / 0.734 | 0.0028 | 0.449 / 0.623 / 0.825 / 0.972 |

Recovery is the mean of fade and brighten at each amplitude (mag per century, injected about the star's median epoch). Holdout
stars brighter than G = 12.5: 92% at 0.3, 94% at 0.4. The dev set is dominated by the crowded bulge pixel 28823, where the z gate
against the comparison stars removes most injected trends.
