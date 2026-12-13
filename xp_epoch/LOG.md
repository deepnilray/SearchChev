# xp-epoch log (newest first, verdict first)

## 2026-12-13: search closed on this method
Verdict: closed. Deepnil agreed to close the spectral-only variable search after the third pilot failed the criteria
fixed on 12 Dec. No full G<15 search, no Phase 2, and no further runner use on this branch.

## 2026-12-13: third pilot result
Verdict: third pilot fails 2 of 3 criteria (false alarms 6.9%, flat-G Be 7.7%); completeness passes (94.7%). No full search.
- Run 49079810484 (2 h 6 min on 2 runners); numbers in FROZEN.md and xp_epoch/pilot/out_v3/pilot_report.json.
- The neighbour correction raised sensitivity (50.5% at 0.3 continuum samples, from 29%) and also raised false alarms
  (matched 5.5% to 6.9%, all constants 11.6% to 15.1%). The any-window test gives most alarms.
- Flat-G Be stars are flagged at about the constant-star rate; variable-G Be stars at 17.4%.

## 2026-12-13: third pilot launched
Verdict: same Be stars, thresholds and pass criteria; adds the same-scan neighbour correction. Results to xp_epoch/pilot/out_v3.
- Per row group, up to 300 non-Be, non-VARIABLE stars with crowding < 0.5 are references. Each reference's spectra divided
  by its median spectrum, minus 1, give fractional residuals per transit. Every target transit is divided by 1 plus the
  median residual of other references in the same scan (|dt| < 0.01 d, |dBP-RP| < 0.3; all colours if fewer than 5;
  a sample with fewer than 5 references is dropped). Injected copies reuse the constant's own correction.
- Independent review found 3 errors, all fixed before the run: partly covered samples were silently left uncorrected;
  an additive correction would under-correct Be stars at H-alpha (now multiplicative); stars lost for lack of references
  were hidden in be_no_data (now counted as no_ref_cover). 15 unit tests pass; smoke run on synthetic data passes.
- Runners: other dr4-engine jobs are busy, so this run uses at most 2 shards at once.

## 2026-12-13: second pilot result
Verdict: second pilot fails 2 of 3 criteria (false alarms 5.5%, flat-G Be 7.5%); completeness passes (82.9%).
- Run 49074525532; numbers in FROZEN.md and xp_epoch/pilot/out_v2/pilot_report.json. H-alpha again at RP sample 16.
- Likely cause of the extra false alarms: slow instrument drift over the mission seen by the time-trend statistic.
- Next: pilot 3 subtracts, transit by transit, the median residual spectrum of other non-variable stars of similar
  colour in the same row group observed in the same scan (within 0.01 d), before the instrument fit. Same thresholds
  and pass criteria.

## 2026-12-13: second pilot launched (Deepnil chose to run it)
Verdict: method revised to remove instrument effects; same Be stars, thresholds and pass criteria as the first pilot.
- Probe 6 (xp_epoch/phase0/probe6_report.txt): transit_id bits 12-14 = CCD row (values 1-7), bit 15 = field of view,
  bits 0-10 follow the across-scan position.
- Per source and band, each normalised sample is fitted against field of view, CCD row and across-scan position
  (ridge, one 5-sigma clip); gate and window class are left out because they follow the star's own brightness.
- Each window now has two statistics on the residuals: robust scatter R (dof-corrected) and a time-trend statistic T
  (variance explained by a cubic Legendre in time, in units of the robust residual variance). Window z = max of the two.
- Thresholds and pass criteria unchanged from the first pilot. Results go to xp_epoch/pilot/out_v2.

## 2026-12-12 (night): Phase 1 pilot result
Verdict: pilot fails all three pre-set criteria; the full search and Phase 2 do not start on this method.
- Run 49030461020: 1,960 Be stars, 1,075 matched constants, 16,355 pool constants. Numbers in FROZEN.md and
  xp_epoch/pilot/out/pilot_report.json.
- Flat-G Be recovery 6.3% (criterion 10%), false-alarm rate 2.6% (criterion 1%), injection completeness 47.5% at
  line flux one continuum sample (criterion 50%). H-alpha located at RP sample 16 on both halves.
- Likely cause: instrumental shape changes between transits far above the quoted errors. A revised pilot would model
  the per-transit shape against instrument covariates before testing for variability.

## 2026-12-12 (late): Phase 1 pilot launched
Verdict: pilot code reviewed twice (14 errors fixed) and launched; pass criteria fixed before any result.
- Sample: SIMBAD Be* with a Gaia DR3 id, mapped to DR4 (probable_match), G<15, located in the XpEpochSpectrum golden
  sample; up to 5,000 drawn at random (seed 20261212). One constant star per Be star from the same row group (nearest in
  G/0.3, BP-RP/0.1, blended-transit fraction/0.1, within 3 sigma), not flagged VARIABLE, not a known Be star; plus up to
  10 extra constants per row group for the noise model.
- Statistic: each transit divided by its summed BP+RP flux over the samples present in 90% of transits; per 3-sample
  window, robust scatter over transits / median error (R); shape75 = 75th percentile of per-transit reduced chi2.
- Noise model: 200 nearest constants of the other half (by random key) in G, BP-RP, crowding; robust z of log R.
- Thresholds fixed now: H-alpha window z>5, shape z>5, any window z>6. "Flat G" = not flagged VARIABLE by DR4.
- Pass criteria fixed now: false-alarm rate on matched constants <= 1%; injection completeness >= 50% at line flux equal
  to one continuum sample; >= 10% of flat-G Be stars recovered.
- H-alpha location is found on one half of the Be stars and applied to the other. CaT and TiO windows still need a
  pseudo-wavelength calibration; until then the any-window statistic covers them.
- Per-source outputs are keyed by random keys; key -> source_id maps and the flagged list are sealed.

## 2026-12-12
Verdict: Phase 0 passes. Epoch XP spectra for G<15 can be read in bulk; nobody has published this search. Next: Phase 1 pilot.
- Access (probes 1-4, reports in xp_epoch/phase0/): the full xp_epoch_spectrum (121 billion rows, 119 TB per the DR4 content page)
  is a DataLink product only, and the ESA DataLink links endpoint returned HTTP 500 for every ID form on 12 Dec; anonymous
  DataLink is capped at 50 sources per call. ARI TAP returned HTTP 500. Not TAP tables.
- Bulk: Gaia/gdr4/Golden_sample/XpEpochSpectrumGoldenSample/ on the DR4 CDN holds 23,173 Parquet files, 7.21 TB
  (plus XpEpochCrowdingGoldenSample, 1,788 files, 39.9 GB). Probe 4: 6,503 of 6,513 G<15 gaia_source stars (99.8%) in
  4 files spread over the sky are present; about 45-50% of golden-sample sources are G<15, so it holds roughly 80 million sources.
- Format: one row per transit; BP and RP each 60 samples (pseudo_wavelength, flux, flux_error, masked_samples) plus gate,
  AC window, rates and CCD flags. Median 90 rows per source (max 138), about 95 kB per source compressed.
  Partially calibrated, so transits are compared by forward modelling (GaiaXPy) or within-source normalisation.
- Counts (ESA TAP, gaiadr4.gaia_source): G<13 7,296,101; G<14 16,765,990; G<15 36,699,809.
- G<15 stars are interleaved with fainter golden-sample stars in every row group, so a full search reads all 7.2 TB.


## 2026-12-11
Verdict: Phase 0.2 and 0.3 pass on the literature; Phase 0.1 (access, format, volume) waits on a one-runner probe.
- Prior work (DR4 papers 2612.xxxxx and arXiv since 2 Dec 2026): no all-sky search for spectral variability in epoch BP/RP spectra.
  Closest: ESP-ELS H-alpha on mean spectra only (Frémat et al. 2612.06096); ap_xp_epoch gives Teff and H-alpha EW time series
  from epoch RP for 8,796 ultracool dwarfs only (Creevey et al. 2612.04802); RVS per-transit emission-line probability for
  G_RVS <= 13 (rvs_epoch_parameters_single, Ca II/Paschen region, not XP); LPV catalogue uses epoch RP only for C/O typing
  (2612.06074); Huijse et al. 2612.03624 (vari_unsupervised) uses mean XP and names epoch XP spectra as future work (scoop risk).
- Format (DR4 Content & Properties 2612.06191 Sect 7.4): epoch XP spectra are stored as partially calibrated flux arrays on a
  per-transit pseudo-wavelength grid, not flux calibrated; comparison across transits needs forward modelling (GaiaXPy).
- vari_short_timescale exists in DR4 (doc data model 25.19.17). epoch_photometry_ccd (per-CCD G) is published for practically
  all 2.8 billion sources (2612.06191).
- Probe: xp_epoch/phase0/probe.py, workflow xp-epoch-probe.yml (push to xp-epoch touching xp_epoch/phase0/RUN, one runner).
  Reviewed by an independent agent: 6 small issues (link parsing, folder path, unbuffered output, push-failure exit,
  TAP waits, empty row group), all fixed before any run.
