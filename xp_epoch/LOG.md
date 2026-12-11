# xp-epoch log (newest first, verdict first)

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
