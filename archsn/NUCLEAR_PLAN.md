# Channel 21: which of the 51 TNS-reported Gaia DR4 archival transients are nuclear (black-hole) flares?

Frozen 2026-12-19, before `archsn/nuclearcheck.py` was run on any object.  The rules below are fixed now; any later
change is logged under "Deviations" with its date and reason, and the frozen rules of `PROOF_PLAN.md` and
`FROZEN.md` are not changed by this plan (it only adds labels for nuclear transients).

Targets: the 51 objects of `archsn/specz_targets.csv` (positions public on TNS).  Code: `archsn/nuclearcheck.py`,
which reuses the checks of `archsn/sncheck.py` (C1-C15, same code, same thresholds) and adds the tests N1-N6 below.
Each object gets exactly one label:

- **strong TDE candidate**
- **AGN flare**
- **ambiguous nuclear transient**
- **nuclear, SN-consistent**
- **off-nuclear (see sncheck)**
- **insufficient data**

A lookup that fails is UNAVAILABLE, never evidence.  No label or note ever says "not a TDE" because data are missing;
missing data can only keep an object out of "strong TDE candidate" (it is then "ambiguous nuclear transient" with the
data that would settle it listed).

## Literature standard (photometric TDE selection)

van Velzen et al. 2021 (ApJ 908, 4; ZTF TDEs): optical TDEs are blue (blackbody T ~ 1.2-4e4 K) with nearly constant
colour through the decline, while SNe cool and redden; smooth Gaussian rise and power-law (t^-5/3) or exponential
decline; nuclear position.  Hammerstein et al. 2023 (ApJ 942, 9; ZTF-I TDE sample) and Yao et al. 2023 (ApJL 955, L6;
TDE demographics): peak absolute magnitudes about -17 to -22 with most between -18 and -21, rise ~10-40 d, e-folding
decline ~20-200 d, hosts mostly quiescent (green-valley/post-starburst) galaxies without persistent AGN.  Mid-IR dust
echoes (NEOWISE) are common in nuclear flares (TDEs and AGN) and are recorded as support only.

## N0 data sufficiency

Flare points = host-subtracted Gaia G epochs (`sncheck.gaia_lc`: host = median of transits outside
[non-detection - 30 d, peak + 400 d]) in [non-detection, peak + 200 d] with S/N > 5, plus ATLAS nightly difference
fluxes (c, o) in the same window with S/N > 5.  **insufficient data** if there is no Gaia light curve, or fewer than
3 Gaia G flare points and fewer than 3 ATLAS flare points.

## N1 position (nuclear test)

- **off-nuclear**: sncheck C2 PASS (photocentre shift > 3 sigma, permutation p < 0.01, leave-one-out > 2 sigma, 2-D
  scan coverage, shift >= 10 mas) or sncheck C10 PASS (transient-nucleus offset > 3 sigma and > 0.1").  Label
  **off-nuclear (see sncheck)**, whatever N2-N6 say (N2-N6 are still computed and reported).
- **nuclear (C2)**: C2 2-D (flare scan-angle span >= 30 deg, major/minor error ratio < 10) and
  shift + 2 sigma_major < 100 mas.  A shift below the 10 mas floor counts as zero; its upper bound must still be < 100
  mas.
- **nuclear (C10)**: PS1 host extended, offset within 3 sigma of zero, offset < 0.15" and sigma_major < 0.10".  The
  PS1 DR2 mean-position systematic of 0.03" per axis (plus 0.01" frame tie) is in the C10 error budget, so the
  physical scale this test resolves is ~0.1"; it cannot separate a nucleus from a circumnuclear SN within ~0.1".
- **NUCLEAR = YES** if either nuclear rule holds and neither off-nuclear rule does; otherwise **UNKNOWN**.
- If DataLink epoch astrometry is unavailable (HTTP 503 etc.), C2 is UNAVAILABLE and C10 cannot place the transient;
  NUCLEAR is UNKNOWN (never "off-nuclear").

## N2 colour / temperature (TDE criterion a)

*N2a Gaia colour.*  BP-RP of the transient light from host-subtracted epoch BP and RP fluxes (sncheck C8 pairing: BP
and RP of the same transit, both S/N > 3), epochs in [non-detection, peak + 200 d] (observer frame).  Vega colour
with the Gaia DR3 zero points.  Weighted linear fit colour = c0 + s (t - t_peak), errors scaled by sqrt(chi2/dof)
when > 1.  The colour is converted to a blackbody temperature T_col at the host redshift (spectroscopic, else
photometric, else z = 0.1) by synthetic BP-RP of blackbodies through the sncosmo Gaia passbands (Vega), MW extinction
removed with E(B-V) (A_BP - A_RP = 1.34 E(B-V); none if unavailable).
- PASS: >= 3 colour epochs spanning >= 30 d, T_col(weighted mean colour) >= 1.5e4 K, and |s| + 2 sigma_s < 0.5 mag
  per 100 d (nearly constant).
- FAIL: significant reddening (s / sigma_s > 2 and s x span > 0.3 mag), or the colour 2 sigma bluest bound gives
  T_col < 1.0e4 K.
- otherwise INCONCLUSIVE (also when < 3 epochs or span < 30 d).

*N2b Gaia epoch XP spectra* (needs the GaiaXPy DR4 calibration and the epoch spectra; otherwise UNAVAILABLE).
`xpfit.fit_epochs` unchanged (host from quiet transits, template types Ia/Ibc/IIP/IIL/IIn/hot, families as in
PROOF_PLAN deviation (h)), plus a constant-temperature blackbody grid T = 6, 8, 10, 12.5, 15, 20, 25, 30, 40 (x1e3 K)
fitted the same way (per-transit amplitude >= 0, same host model and error scale) to every flare transit in
[non-detection, peak + 150 d].
- PASS: detection S/N >= 5, "hot" beats the best SN family by Delta chi2 >= 25 (the PROOF_PLAN claim threshold), and
  the best blackbody T >= 1.5e4 K.
- FAIL: an SN family beats "hot" by Delta chi2 >= 25 at S/N >= 5, or the best blackbody T <= 8e3 K with Delta chi2
  >= 9 against every T >= 1.5e4 K.
- otherwise INCONCLUSIVE.

*Criterion a* = PASS if N2a or N2b PASS and neither FAILs; FAIL if either FAILs and neither PASSes; else INCONCLUSIVE.

## N3 peak luminosity (criterion b)

M_G,peak from sncheck C4 (brightest host-subtracted Gaia G transit, Planck18 distance modulus, MW A_G = 2.59 E(B-V),
no K-correction).  A lower limit on the true peak brightness, since Gaia samples sparsely.
- spectroscopic z: PASS if -22 <= M <= -18; FAIL if M > -17 or M < -23; else INCONCLUSIVE.
- photometric z only: PASS if -22 <= M <= -18 (reported as photo-z); FAIL if M > -16 or M < -24; else INCONCLUSIVE.
- no redshift: INCONCLUSIVE.

## N4 light-curve shape (criterion c)

*N4a SN template vs TDE model on the same data.*  The sncheck C3 data table (Gaia G/BP/RP host-subtracted + ATLAS c/o
+ PS1 flare epochs, window [non-detection - 30, peak + 100] d) is fitted with (i) the C3 SN set (SALT3, Nugent,
Vincenzi+19 core collapse, same code) and (ii) a TDE model: constant-temperature blackbody (T free in 1e4-5e4 K; deviation 2) times
a Gaussian rise (sigma 3-60 d, rest frame) and either an exponential decline (e-fold tau 10-400 d) or a power law
((t - t_peak + tau)/tau)^(-5/3), at the C4 redshift (fixed if spectroscopic, else free 0.01-0.4 like C3).  All chi2
are divided by max(1, best reduced chi2 among all models).  Delta = chi2(best SN) - chi2(best TDE).
*N4b decline.*  Host-subtracted Gaia G plus ATLAS o (fluxes converted to the same scale by a free ratio) from peak to
peak + 600 d: fit exponential and t^-5/3 power law with free onset; record rest-frame e-fold tau and both chi2.
- PASS: Delta >= 10 and the TDE fit's (rest-frame) tau >= 30 d (exponential) or the power law preferred, with >= 3
  post-peak points spanning >= 60 d in N4b.
- FAIL: Delta <= -10 (an SN template is better), or N4b e-fold tau_rest + 2 sigma < 30 d with >= 3 post-peak points.
- otherwise INCONCLUSIVE.

## N5 single event, quiet baseline (criterion d) and AGN variability

- *C7* (sncheck, unchanged): Gaia G quiet transits with >= 2 separate episodes of > 5 robust-sigma highs, or an ATLAS
  baseline S/N > 5 fraction >= 0.1 = repeated activity (FAIL); PASS if quiet.
- *SF* (stochastic baseline): Gaia G quiet transits only.  Pairs with lag < 1 d (same transit pair, photometric +
  scan-angle noise only) vs pairs with lag > 100 d.  SF ratio = sqrt(median dF^2 (lag > 100 d) / median dF^2 (lag < 1 d)),
  needing >= 20 pairs in each.  Stochastic (AGN-like) if ratio > 1.5.
- Criterion d PASS = C7 PASS and SF not stochastic (SF computed); FAIL = C7 FAIL or SF stochastic; else INCONCLUSIVE.

## N6 host AGN indicators (criterion e) and extras (f)

- *Host AGN indicator* (each counts once): AllWISE W1-W2 >= 0.8 (C9, a persistent pre-flare 2010 measurement),
  Milliquas match (C9), LAMOST/SDSS QSO class (C9), ROSAT 2RXS source within 15" (1990-91, pre-flare persistent X-ray;
  C14).  Criterion e PASS = AllWISE and Milliquas both checked and no indicator; FAIL = any indicator; else
  INCONCLUSIVE.
- *Extras (f), notes only, never decisive:* NEOWISE mid-IR echo 0.5-3 yr after peak (C13 FAIL = strong long echo,
  common in TDEs and in AGN flares); eRASS1 source within 15" (eRASS1 = Dec 2019 - Jun 2020, i.e. after the 2014-2019
  flares: late TDE X-rays or an AGN; the era vs flare date is printed); radio (C5).

## Label decision (in this order)

1. N0 insufficient -> **insufficient data**.
2. N1 off-nuclear -> **off-nuclear (see sncheck)**.
3. AGN: let V = {C7 FAIL, SF stochastic} (true items) and H = host AGN indicators.  If (|V| >= 1 and |H| >= 1) or
   |V| >= 2 -> **AGN flare**.
4. NUCLEAR = YES and criteria a, b, c, d all PASS and e PASS -> **strong TDE candidate**.
5. (a FAIL or c FAIL) and neither a nor c PASS -> **nuclear, SN-consistent** (the note states when NUCLEAR is
   UNKNOWN: the flare is only known to lie inside the Gaia window of the host source).
6. Otherwise -> **ambiguous nuclear transient**, listing which TDE criteria pass, which AGN indicators are present,
   and the data that would settle it.

Supporting numbers for every test, the label, and "what would settle it" are written per object
(`<tag>.json`) and combined in `summary.csv` and `SUMMARY.md`.  A "strong TDE candidate" is a photometric
candidate only; classification needs a spectrum (broad H/He II lines, blue continuum) or X-ray/UV data.

## Deviations
- 1. 2026-12-19, after the first local test object (AT 2015gi) was run, before any other object: the Gaia G structure-
  function test in N5 is biased by host morphology.  Transit pairs < 1 d apart (the two fields of view) share the scan
  angle, longer lags do not, so a constant extended galaxy shows a large "SF ratio" (4.5 for AT 2015gi, whose C7 and
  ATLAS baseline are quiet).  New rule: SF is decisive only on (i) ATLAS baseline difference fluxes, per band, lag
  < 3 d vs > 100 d, and (ii) Gaia G quiet transits after subtracting a scan-angle model c0 + sum_k=2,4 (a_k cos k psi +
  b_k sin k psi) fitted on transits matched to the C2 epoch astrometry (>= 15 matches).  Stochastic if the largest
  decisive ratio > 1.5 (threshold unchanged); INCONCLUSIVE if neither is available.  The raw Gaia SF is reported only.
  This can only remove AGN-variability flags.
- 2. 2026-12-19, same moment and reason: the N4a TDE model's temperature range is 1e4-5e4 K (was 8e3-5e4 K).  On
  AT 2015gi the fit ran to the 8e3 K bound, i.e. the "TDE" model was acting as a generic cool transient and could beat
  SN templates without being TDE-like.  Restricting T to the TDE range (van Velzen+2021: 1.2-4e4 K) makes criterion c
  harder to pass; it cannot create a TDE candidate.

### Deviation 3 (19 Dec 2026, before the 51-object run; only AT 2015gi and AT 2017kjm had been run as tests)
The structure-function test (N5) can return a "white" (non-AGN) result from noisy data that could never have shown AGN
variability (independent review finding). A "white" result now counts as PASS only if the ATLAS baseline per-point noise
(robust sigma) is below 0.05 x the quiescent host flux (Gaia G median of quiet transits, converted to uJy), or if the
scan-angle-corrected Gaia series was used; otherwise N5 is INCONCLUSIVE, which blocks "strong TDE candidate". This change
can only make a TDE label harder to reach.
- 3. 2026-12-19, after the first full GitHub run (archsn-nuclear run 50498406277, judged unusable): label step 5/6 no
  longer apply when NUCLEAR is UNKNOWN.  An object whose position is unconstrained (neither nuclear nor off-nuclear by
  N1) is labelled **insufficient data** with the note "position unconstrained", unless step 3 (AGN flare) decides it.
  The plan text had allowed "nuclear, SN-consistent" with an UNKNOWN position; that contradicts the label's meaning,
  and it gave AT 2017kjm (off-nuclear by C2 in sncheck) a nuclear label when C2 timed out.  This only removes nuclear
  labels.
- 4. Same date and reason: N1 gains one off-nuclear rule usable without C2.  The flare light falls inside the Gaia
  window of the host source (AC half-width 1.06"), so if the Gaia DR4 mean position lies more than
  1.06" + 0.1" + 3 sigma (sigma = PS1 position error, PS1 systematic and frame tie in quadrature) from an extended PS1
  nucleus, the flare is off-nuclear.  This can only add off-nuclear labels.
- 5. Same date and reason: the N2b "cool blackbody" FAIL now also needs XP detection S/N >= 5 (AT 2017kjg had been
  failed at S/N 0.0).  This only removes FAILs.
- Implementation fixes (no rule change), same date: (i) criterion b no longer depends on the C4 VizieR sweep finishing
  (it timed out on every runner): the redshift is taken from host_z.csv, the C1/C15 host spectra outside the flare,
  or the published sncheck C4 redshift, in that order of preference for spectroscopic values, and M_G,peak is computed
  with the same formula as C4; (ii) epoch astrometry is read first from an actions/cache keyed by source_id, then from
  the per-transit tables an earlier run published (identical input to the C2 fit), and only then fetched from DataLink
  (3 tries, 300 s read timeout, 30/90 s back-off), in a background thread so it can use the whole per-object budget
  (now 1200 s); (iii) if the fetch still fails for one of the 12 sncheck objects, its published C2 and C10 results are
  reused and marked "reused".
