# xp-epoch log (newest first, verdict first)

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
