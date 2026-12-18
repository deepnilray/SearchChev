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
