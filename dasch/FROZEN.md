# Frozen thresholds (committed before any full-sky run)

Everything below is fixed before the full run. Test-field tuning ends with this commit; changing any number afterwards
requires a new version of this file and a re-run of the injection-recovery test. `tests/test_core.py` checks that the code constants match this file.

## Data
- DASCH DR7 public API (querycat / lightcurve / queryexps). Reference catalogue: APASS (DASCH photometry is on the blue
  photographic system calibrated to APASS B, `magcal_magdep`).
- Targets: Gaia DR4 (ARI TAP, `gaiadr4.gaia_source`) stars with 9.0 <= G <= 14.5 inside one nside=64 nested HEALPix pixel (about 0.84 deg2);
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
- TREND (fade or brighten): |z_slope| > Z_CAND, |change over the data span| > TREND_MIN_CHANGE = 0.3 mag, |slope| > 3 x its Theil-Sen error,
  and the trend direction supported by at least MIN_SERIES_SUPPORT = 2 independent series.
- LEVEL_VS_MODERN: |z| > Z_CAND on the colour-corrected residual of (median 1975-1992 level minus APASS stdmag) (robust quadratic in Gaia BP-RP fitted over the pixel's stars, then z against same-magnitude comparators), |residual| > LEVEL_MIN_DIFF = 0.4 mag, at least 8 points in 1975-1992.
- EPISODE (dim or bright): a run of EP_MIN_RUN = 4 consecutive plates, each more than EP_MIN_OFF = 0.5 mag from the star's median on the same side,
  spanning at least 2 plate series, with noise-weighted mean-shift significance > Z_CAND.
- AMPLITUDE: |z_sigma| > Z_CAND on the robust scatter, 95th-5th percentile range > AMP_MIN = 0.5 mag, and scatter above twice the noise floor in at least MIN_SERIES_SUPPORT = 2 series.
- Excluded from `candidates_raw.csv`: any other Gaia G < g+1.5 source within 30 arcsec (neighbour), and any VSX entry within 5 arcsec
  (written to `known_variables.csv`, used as positive control).

## Outputs per pixel
`candidates_raw.csv` (before any prior-art check), `known_variables.csv`, `metrics.csv.gz` (all stars), `calibration_table.csv`, `field_summary.json`, `lc/<gaia_id>.csv` per candidate.

## Cross-match quality (added before the full run, after the first test fields)
- A target is dropped if two Gaia stars match the same APASS source, or if the APASS stdmag differs by more than 1.2 mag from the blue magnitude
  expected from Gaia G and BP-RP (wrong source). APASS cone radius adapts to stellar density (120-1000 arcsec).
- Known variables (VSX within 5 arcsec) are always kept when a crowded pixel is subsampled (cap 6000 targets).
