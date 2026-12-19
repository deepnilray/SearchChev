# Channel 21: proving what the 42 TNS-reported transients are

Frozen 2026-12-18, before any Gaia epoch spectrum of a target has been opened.  Any later change is logged at the
end of this file as a deviation, with its date and reason.

## Evidence used (all public)

1. **Gaia DR4 epoch BP/RP spectra** (`xp_epoch_spectrum`, DataLink) for every transit of each source, 2014-2019:
   spectra taken during the explosion.  Fetched by `xpfetch.py`.
2. **Host redshifts**: spectroscopic (DESI DR1, SDSS, LAMOST, 6dF, 2dF, SIMBAD) and photometric (WISE-PS1-STRM,
   2MPZ / WISExSuperCOSMOS, Legacy Surveys DR10 when available).
3. **Independent light curves at the flare dates**: ASAS-SN Sky Patrol, NEOWISE single exposures, ZTF (2018-2019
   flares), Catalina (CRTS), and ATLAS forced photometry when the author's account is available.

## The three failure points and how each is closed

**1. Faint sources (G 17-20) give noisy single-transit spectra.**
All transits are modelled jointly.  The host spectrum is fixed from every pre-flare and post-flare transit (dozens
per source, high signal), and the transient is fitted to all flare transits at once as host + scaled supernova
template, forward-modelled through the Gaia instrument (GaiaXPy), so no transit is averaged or flux-calibrated by
hand.  The epoch G, BP and RP photometry enters the same fit.  Each target gets a measured signal-to-noise of the
transient component; the classification is only reported where that S/N passes the gate below.

**2. Low spectral resolution (R ~ 20-70).**
Classification uses only features Gaia resolves: the Halpha emission line in RP (present in type II, absent in Ia),
the blue-UV suppression and the 6150 A Si II / Ca II absorption troughs of type Ia, and the continuum colour and its
change with phase.  Templates (Hsiao Ia; Nugent / SNANA II-P, II-L, IIn, Ib/c) are placed at the host redshift and
at the phase given by the light curve, so redshift and phase are fixed, not free.

**3. The method is new and untested on DR4 epoch spectra.**
Two gates must pass before any target result is unsealed:
- **G-ctrl**: Gaia-alerted supernovae of published type, fetched in the same job, run blind through the frozen
  pipeline.  Pass: correct type for >= 80% of controls in each magnitude bin where a target classification is
  claimed, with no Ia/II confusion above 10%.
- **G-inj**: template supernovae of known type injected into the real epoch spectra of quiet galaxies at the
  targets' magnitudes and host contrasts.  Pass: >= 90% correct type at the transient S/N threshold chosen for
  claims; that S/N threshold is set from this test before the targets are opened.

## Outcome labels (fixed now)

- **SPEC-CLASS (Gaia XP)**: passes the S/N threshold and the template fit prefers one type with Delta chi^2 >= 25
  over every other type.  Reported to TNS as a classification report (spectrum source: Gaia DR4 epoch BP/RP).
- **PHOT-CLASS**: spectrum below threshold but the joint light curve (Gaia + independent surveys) and the absolute
  magnitude at the host redshift fit one type with Delta chi^2 >= 25.  Reported in the paper, not to TNS.
- **CONFIRMED-REAL**: the brightening is seen in at least one independent survey at the same dates.
- **UNRESOLVED**: none of the above.  Reported as such.

Every target ends with one label; all labels, failures included, are published.

## Deviations
- 2026-12-18, before any target spectrum was opened (code review): (a) Nugent templates count days from explosion, so
  light-curve phases are shifted by each template's rest-frame V-peak phase (Hsiao 1.75 d, Ib/c 19.25, IIP/IIL 11,
  IIn 20); (b) every chi^2 is divided by the reduced chi^2 of the quiet transits about the host model when it exceeds
  1, so Delta chi^2 >= 25 is not inflated by underestimated epoch errors; (c) host redshifts whose provenance is not
  an exact spectroscopic match are searched within +-0.05 instead of fixed; (d) G-ctrl is scored per alert-magnitude
  bin as the plan states.
- 2026-12-18, before any target spectrum was opened (independent audit): (e) the fit workflow ran on Python 3.11, where
  the pinned scipy 1.18.1 does not install, so the first archsn-fit run failed at pip; it now uses Python 3.13, the
  version the pipeline was verified on. (f) The Gaia alerts index (gsaweb) is unreachable from GitHub runners, which
  made fit_targets.py fail outright; controls now come from archsn/alerts_index.py (gsaweb, else TNS objects whose
  discovery name is a Gaia alert, typed by their TNS classification), and xpfetch.py and fit_targets.py share it, so
  the spectra fetched are the controls fitted. Controls are drawn as 9 per type in each alert-magnitude bin
  (16.5-17.5, 17.5-18.5, 18.5-19.5) instead of the 25 brightest of each type, which had left the fainter bins, where
  the targets lie, without controls. (g) G-inj is implemented in inject_xp.py and runs as its own job after the fit;
  its rule is stated in that file and its output is pub/inject/gate_inj.json. (h) Claim rule made explicit: the
  type decision compares families (Ia; II = IIP, IIL, IIn pooled; Ibc; hot), exactly as the gates score them; a target
  is claimed only if its S/N passes the G-inj threshold and its peak-G bin has at least 5 classified controls with
  >= 80% accuracy in gate_ctrl.json. Targets with peak G > 19.5 have no control bin and rest on G-inj alone, which is
  stated wherever they are reported. Ibc has no controls (the alerts give too few typed Ibc), so an Ibc result is
  reported only with that caveat. (i) The epoch G, BP and RP photometry is not yet part of the fit (the text above
  says it is); the light curve fixes only the phase window. It enters the PHOT-CLASS step instead. (j) Peak absolute
  magnitude at the host redshift is checked for every target with a redshift: transients brighter than M = -20 (no
  K-correction) are reported as luminous transients (SLSN, TDE or AGN possible), never as a normal supernova type,
  unless the spectrum fit prefers a supernova over the hot template by Delta chi^2 >= 25.

- (k) 2026-12-18: Gaia-alerted controls are their own Gaia sources with epoch spectra only while the supernova was bright (diagnostic run archsn-diag), so they are fitted host-free; gate G-ctrl then tests spectral type discrimination and G-inj (passed: 96.6% correct, 1.5% Ia/II confusion among 206 classified injections) tests host contamination.
- (l) 2026-12-18, after gates G-ctrl (93.9%% correct, 3%% Ia/II confusion, every magnitude bin >= 90%%) and G-inj passed and target results were unsealed: a spectral type is claimed only if the implied peak absolute magnitude at the fitted redshift lies in that type's known range (Ia -17.5 to -20; II -14 to -19.5; Ibc -15 to -19.5). This only removes claims. It vetoes three fits that sit at the edge of the redshift grid (AT 2015gw, AT 2016jmg and AT 2017kjj; M -22 to -24). PHOT-CLASS gate (light curves) failed (69%% correct, 15%% confusion), so no light-curve-only types are claimed.
- (m) 2026-12-19: added the 'is it a supernova at all' score (archsn/snscore.py; rules S1-S4 frozen in its docstring before any target score is opened). Validated on typed Gaia-alerted supernovae (sensitivity) and a random sample of 60 nuclear-group flares (false-positive proxy). Label: SUPERNOVA-LIKE (photometric). The astrometric-offset signal is deferred, because epoch astrometry needs per-source DataLink.
