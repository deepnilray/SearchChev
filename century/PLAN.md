# Century-scale brightness changes: DASCH plates vs Gaia (pre-registration)

Written 12 Dec 2026, before any DASCH data for this project were fetched. Phase 1 below is the go/no-go gate.
Thresholds for the all-sky run (Phase 3) will be frozen in `century/FROZEN.md` with a hash before that run.

## Prior failures this design answers
- Schaefer 2016 (arXiv:1601.03256): KIC 8462852 fading 0.165 mag/century from DASCH.
- Hippke et al. 2016 (arXiv:1601.07314) and Lund et al. 2016 (arXiv:1605.02760): such trends are common in DASCH and
  come from calibration systematics, above all the step across the Menzel gap (1953-1969, when the plate series and
  emulsions change, with Damon North Blue dominating afterwards); usable accuracy about 0.1-0.2 mag/century.
- Raouph & Schrimpf 2026 (A&A 707, A7; arXiv:2601.06859): synthetic plate-band photometry from Gaia DR3 XP spectra
  through emulsion + filter + atmosphere responses (used in Phase 2, and cited).

## Data (century/samples.py, century/fetch.py)
- Targets: KIC 8462852; the Lund et al. KIC "twin" sample (Teff 6584 +/- 100 K, R 1.699 +/- 5 %, log g 4.124 +/- 10 %);
  the Hippke et al. sample (Teff 6700-6900 K, Kp 11.5-12.2, log g 3.8-4.2, within 3 deg of KIC 8462852); the Lund et al.
  Tycho-2 F3 IV/V stars at |b| >= 30 deg (Tycho-2 spectral types, III/231).
- Sample notes (12 Dec, from the first data pulls, before any light curve): the original KIC comes from MAST kic10
  (CDS is unreachable from GitHub runners). The Lund/Hippke KIC cuts give ~5,500 stars without a magnitude limit, so
  Hippke et al.'s 9 < g < 14 is applied (they had 513). The Tycho F3 list has ~2,500 stars at |b| >= 30 deg now that
  DASCH covers more sky; a fixed random subset of 971 (Lund et al.'s number) is used.
- For each target a field ensemble of up to 20 Gaia DR3 stars within 0.5 deg (widened to 1, then 2 deg, until at
  least 40 candidates pass the cuts; the probe run showed 1-2 deg cones time out in the Kepler field): |dG| <= 1,
  |d(BP-RP)| <= 0.3, RUWE < 1.4, not flagged variable in DR3, >30" from the target, each with >= 60 frozen-clean DASCH
  points. Twins: ensemble members with |dG| <= 0.5 and |d(BP-RP)| <= 0.2. All ensemble members are also scored, as
  the comparison (null) population.
- DASCH DR7 light curves (magcal_magdep), cleaned with the frozen flags of dasch/analysis.py (reused, not modified).

## Model (century/model.py)
1. Per plate, leave-one-out local zero point: weighted ridge fit of (m - level) on catalogue B and Gaia BP-RP over
   the other field stars, evaluated at the star's catalogue values. Needs >= 5 other stars on the plate.
2. Additive corrections per plate series x {epoch block (pre-gap / gap / post-gap), colour bin, magnitude bin,
   plate-centre distance bin, distance-from-limit bin}, fitted only on comparison stars of the other cross-fit fold.
3. Statistics per star: D = post-gap minus pre-gap robust mean (cluster-robust error, 2-yr clusters); full-span trend S;
   within-era trends; strongest single episode (5, 10, 20 yr windows).
4. Scores: z = (value - median of >= 5 twins) / sqrt(sigma^2 + sigma_sys^2), sigma_sys from comparison stars of the
   other fold in the same G bin. A star is flagged if |zD| >= 5 or |zS| >= 5, or its episode z exceeds the
   (1 - 0.0005) quantile of comparison stars of the other fold.

## What Phase 1 reports
- Reproduction: distribution of raw (uncorrected, WLS as in the papers) trend t-statistics, the fraction beyond 3 and
  5 sigma, the 1970-split results, and the same after correction; KIC 8462852 raw and corrected; the stars named as
  trending in Lund et al. Table 1 and Hippke et al.
- Century-change limit vs G: the 5-sigma D among comparison stars by G bin.
- False alarms: flagged fraction among comparison stars.
- Injection-recovery: linear fades/brightenings (A per century), steps (epoch uniform 1900-1985) and single episodes
  (5-20 yr) of 0.1, 0.2, 0.3, 0.5, 0.7, 1.0 mag, both signs, added to the corrected light curves of up to 4000
  unflagged comparison stars, scored with the same tables.

## Gate (fixed now)
GO to Phases 2-3 only if, for stars with G <= 12, 0.2 mag linear changes and 0.2 mag steps (both signs) are recovered
at >= 50 % AND the flagged fraction of testable comparison stars is <= 0.002. Otherwise stop and report why.
Any failed check gives UNVERIFIED, never a claim. No star is called a discovery.
