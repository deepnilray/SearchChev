# Frozen rules: Rubin public-alert completeness for known periodic variables

Written 2026-12-12, before any Rubin alert for a listed star (variable or control) was looked at. The rules are
the code in `core.py` and `score.py`; this file states them in words. Where the two differ, the code governs and
the difference is reported as a deviation. SHA-256 of `core.py`, `score.py` and this file are in `SHA256SUMS`.

## Question
Of the brightness changes that known periodic variables were predicted to show inside Rubin's alert footprint
during the scoring window, what fraction produced a public alert (a DiaSource carried by the brokers) of the
right sign, and how does that compare with the rate at which constant stars show alerts in the same windows?

## Scoring window
2026-12-20 00:00 UTC to 2027-02-18 00:00 UTC (MJD 61394 to 61454 UTC). Times in the files are geocentric MJD TAI
(TAI = UTC + 37 s). Event windows are cut to this window.

## Sample (fixed by the build, listed in the deposited CSVs)
- Sky: HEALPix order-5 tiles of the ZTF DR23 HATS light-curve set whose centres have RA 30 to 210 deg,
  Dec -25 to +5 deg and |b| >= 10 deg (stars near a tile edge can lie up to about 1 deg outside these limits), restricted to nside-8 pixels where ALeRCE showed LSST alerts on >= 3 nights in the 30 days before
  the build (only if >= 20 tiles remain and the paging reached back the full 30 days), shuffled with seed 20261212; the first 80 tiles.
- Variables: Gaia DR4 sources whose most probable `vari_classifier_result` class maps to ECL (eclipsing),
  RR (RR Lyrae) or LPV (Mira / long-period) with probability >= 0.5, plus SearchChev catalogue stars
  (doi 10.5281/zenodo.24867256) matched at 1" (class ECL if its channel is eclipse, else PER).
- Light curves: ZTF DR23 r band (g where enough), the best-sampled object within 1.5", catflags = 0, mag error < 0.2,
  >= 40 r epochs, ZTF median r 16.5 to 20.5.
- Model: Fourier series in magnitude (K = 12 ECL, 10 RR, 3 LPV, 4 PER harmonics), period refined by least squares;
  fold quality PDM theta <= 0.6. Period: lowest phase dispersion among Lomb-Scargle candidates, ties within 3 % to
  the shortest; for ECL a one-dip fold is doubled only if, folded at twice the period, the two minima differ in
  depth by more than 3 sigma and 0.02 mag. ZTF HMJD is taken as UTC-based (TDB would shift times by 69 s).
- Controls: Gaia DR4 NON_VARIABLE, RUWE < 1.4, no DR4 classifier result of any kind, not a SearchChev star,
  G 16.5 to 20.8, > 5" from any VARIABLE / POSSIBLE / classified / SearchChev source, seeded sample per tile drawn before any light curve was read; kept if >= 100 r epochs, median r
  16.5 to 20.5, reduced chi-square about the weighted mean < 2 and Lomb-Scargle false-alarm probability > 0.01;
  at most 30 per tile.

## Predicted events
- An event is the stretch of phase where the model is beyond half the excursion from the model's median level:
  the faint extreme (eclipse or minimum) for ECL, the bright extreme (maximum) for RR, both for LPV and PER.
- Event centre time: model extreme phase, propagated with the fit covariance; heliocentric to geocentric at
  Cerro Pachon. Timing sigma = f_class x sqrt(sigma_fit^2 + floor^2), floor = max(0.002 P, 60 s).
- f_class is fixed by a back-test on ZTF alone (eligible stars only): refit on all but the last 730 days, then measure the time shift
  of the last 365 days (1 to 2 years of extrapolation, as for the real predictions); shifts whose fit is not
  constrained are dropped. f is set so that 90 % of |z| lie within 1.645 sigma, never below 1; classes with < 20
  tests take the largest measured f, and if no class has 20 tests f = 3. Values are in `calibration.json`.
- Window = centre +/- (duration/2 + 3 sigma).
- Eligible star: it has a back-test, the period fitted on the early data alone agrees with the full-data period
  to 0.1 %, and its fold has PDM theta <= 0.25. Only eligible stars set f_class and only their events can qualify;
  the rest stay listed with eligible = False. (These two cuts were chosen after looking at the ZTF back-test, where
  alias switches and noisy folds gave a 19x ECL factor, and before any Rubin alert was read.)
- Qualified event: eligible star, duration > 0, sigma <= 0.25 x duration, |predicted delta m (r)| >= 0.10 mag. Only qualified
  events enter the headline numbers; all events are listed.

## How an event is scored
- Association: an alert DiaSource belongs to the star if it lies within 1.0" of the star's Gaia position moved by
  proper motion to the visit epoch, with |psfFlux| / psfFluxErr >= 5.
- Observed: the window contains a neutral visit, meaning DiaSources or forced sources of >= 2 distinct other
  objects within 0.2 deg of the star (the star's own objects excluded) with midpoints within 30 s of one another.
- Caught: an associated DiaSource inside the window whose difference-flux sign is the expected one
  (negative for a faint event, positive for a bright one).
- Primary result: C_observed excluding LPV (`C_observed_excl_LPV`) = caught / observed among qualified ECL, RR
  and PER events. LPV is reported only by class, because its difference-flux sign depends on the unknown phase of
  Rubin's template. Also reported: C_observed over all classes, C_stream = caught / all qualified events,
  the fraction observed, results by class, and splits by median r, |delta m|, duration, |b|, |ecliptic latitude|
  and Dec (bin edges in `score.py`). 95 % intervals are Wilson intervals.
- Per-visit efficiency: for each neutral visit inside an observed qualified window, whether an associated
  DiaSource of the right sign lies within 30 s, binned by the predicted |delta m| at that visit.
- Controls: (a) per-visit false-alert rate, the fraction of neutral visits in the scoring window with an
  associated DiaSource of either sign; (b) chance-catch rate, scoring each control in the qualified windows of a
  paired variable (nearest median r in the same tile, seeded), and the excess C_observed minus that rate.
- Stars the fetcher could not reach are reported as not fetched and left out; they are never counted as misses.

## Expectations stated in advance (direction only)
- C_observed (excluding LPV) is above the control chance-catch rate.
- Catch rates rise with |delta m| and fall toward fainter median r.

## Build as run
GitHub Actions run 48967585779 (build) and the rubin-prereg-merge run of 2026-12-12 on branch rubin-prereg. The
ALeRCE LSST footprint query returned errors, so tiles were not restricted to the alert footprint; whether each
event window was observed is decided at scoring time from neutral visit evidence, as above.

## Data access at scoring
Alerts are read from the ALeRCE LSST service (`fetch_alerts.py`). That file is an adapter, not a rule: if the
service changes or another broker must be used, the change is written in `DEVIATIONS.md` with its reason and date,
and `core.py` / `score.py` are run unchanged. Any other departure from this file is also logged there.

## Order of steps
1. Build (this branch, GitHub Actions) and hash the files.
2. Deepnil Ray (ORCID 0000-0001-8779-0700) deposits the files on Zenodo before 2026-12-20 00:00 UTC.
3. No alert for any listed star is queried before the window closes on 2027-02-18.
4. Fetch, score with these files unchanged, report every number above and every deviation.
