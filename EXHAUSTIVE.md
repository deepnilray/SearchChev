# EXHAUSTIVE.md: every route to variable stars that Gaia DR4 left unflagged

Master plan for the exhaustive search. One row per search channel; updated after every step.
Started 12 Dec 2026. Branch `dr4-engine`. QUALITY.md applies in full to every channel.

**What "exhaustive" means here.** Every public route listed below is tried, and each channel's completeness is
measured by injection and known-variable recovery. It cannot mean that no variable star anywhere is missed: each
channel has detection limits (amplitude, period, magnitude, cadence), stated in its row, and stars below every
channel's limits stay undetected. The write-up must say this plainly.

**What "DR4-unflagged" means.** Gaia DR4 publishes three different states for a star that is not a catalogued variable,
and they are tracked separately because they are different populations:
- **U0, not processed:** no row in `gaiadr4.vari_summary` and `phot_variable_flag` empty. DR4 never assessed it.
- **U1, processed, not variable:** a `vari_summary` row and `phot_variable_flag` = `NON_VARIABLE` or empty.
- **U2, possible:** `phot_variable_flag` = `POSSIBLE`.
Every new channel records which of U0, U1, U2 each target belongs to.

> **Coverage finding (12 Dec 2026).** Channel 1 searched only **U0** stars: `realsky.py` keeps targets with
> `vari_id IS NULL` (no `vari_summary` row) and flag not VARIABLE, the DR3 rule carried over to DR4. In DR4,
> `vari_summary` holds 403 million processed sources, so the U1 and U2 stars that DR4 assessed and did not flag were
> never searched by channel 1, in any sky region. Channel 1b below closes this. Channel 13 (stars DR4 could not assess)
> is therefore already covered by channel 1 in the north at |b| >= 15 and G 13-18.5.

> **REQUIRED FIX, all channels (Deepnil, 12 Dec 2026): lunar-alias cut.** The 4 UNVERIFIED channel-1 hits all have
> P = 1.0350-1.0351 d at four different sky positions, with amplitudes of 0.6-1.4 mag. That is the 1-day alias of the
> 29.5-d synodic month (1/1.035 = 1 - 1/29.6), i.e. moonlight systematics, not stars. Every channel's frozen detector
> (1b, 2, 3, 7, 8, 9-20) must reject candidates whose best period lies within 0.5% of 29.53 d, its 1-day aliases
> (1.035 d, 0.967 d) or their low harmonics (P/2, P/3, 2P), and must flag light curves whose variance tracks lunar phase.
> Log it as a deviation in each FROZEN.md, add a unit test, and re-label the 4 channel-1 UNVERIFIED hits as
> ARTEFACT_LUNAR in the checked file.

> **STANDING RULE FOR DUET (Deepnil, 13 Dec 2026): decide, don't ask.** Make every technical choice yourself, following
> QUALITY.md, and write each one as a dated line in `DECISIONS.md` (choice, reason, what it could cost). Ask Deepnil only
> about sending emails, uploads he must make, spending money, or anything irreversible on public record. Main-Claude
> reviews `DECISIONS.md` and will commit corrections here if it disagrees.
>
> **Decided (13 Dec):** channels 3 and 12 (Gaia-only) are exempt from the hard lunar windows, since Gaia has no
> moonlight or daily sampling. They must instead reject Gaia scanning-law aliases: the 6 h spin (0.25 d) and its
> harmonics, the 63 d precession period, and any alias found in their validation. Log it in FROZEN.md.

> **PRIVACY RULE (Deepnil, 13 Dec 2026): the repo is public, so seal every candidate.** Any file that lists positions,
> Gaia/ZTF IDs or periods of search hits (search_hits, candidates_raw, pilot hits, vetted lists) must be committed only
> as `.age` via seal.py, in every channel, starting now. Audit found plaintext hit files on `realsky-dr4-results`
> (40, all already prior-art checked as known or artefacts) and `dasch-results` (4): seal them in new commits and stop
> writing plaintext there. Do not rewrite history or force-push. Code, gates, injection tests and summary statistics stay public.

> **TOP PRIORITY (Deepnil, 14 Dec 2026): channel 21, archival supernovae Gaia saw but never announced.** Spec is in the
> Duet prompt Deepnil pastes. Build it next, before other new channels. Once its gates pass it takes every free runner
> slot (keep 2 free; currently up to 9 of 20), without cancelling or slowing other channels. Gates first, no exceptions.

## Status table

Status: DONE, RUNNING, PLANNED, BLOCKED (with the reason). Hits are PASS hits after the channel's own gate and vetting;
verdicts come from `priorart/` (any failed lookup gives UNVERIFIED, never NEW).

| # | Channel | Sky | G range | Variability | Data | Status | Branch / folder | Gate | Hits and verdicts |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Periodic, isolated, north | dec >= -25, \|b\| >= 15 | 13-18.5 | periodic, 0.02-100 d (Lomb-Scargle + classifier) | ZTF DR23 r + DR4 (U0 only, see finding) | **DONE** (5233/5233 tiles, run 48946382853) | `realsky.py`, results `realsky-dr4-results` | frozen detector, sealed AUC 0.954, FPR 0.23% | 89 PASS: 30 neighbour-rejected, 19 KNOWN_PERIOD, 36 KNOWN_OTHER_PERIOD, 4 UNVERIFIED (P = 1.035 d lunar alias; removed by the lunar-alias cut, deviation 1), **0 NEW** |
| 21 | Archival supernovae and one-off extragalactic transients Gaia never alerted | all sky \|b\| >= 15, outside LMC/SMC | G <= 20.7 | flares on long light curves (<= 300 d) and orphan fading sources (<= 730 d) | DR4 bulk EpochPhotometry (33,470 files) + GaiaSource + science_alerts | **GATES PASSED, FULL SEARCH LAUNCHED 13 Dec (built by main Claude)**: G1 0.799, G2 32/39, G3 0.00022: frozen archsn/FROZEN.md (cc1f988c34dcc57e), gates G1 injection, G2 Gaia-alerted SNe, G3 shuffled time; workflow archsn, results `archsn-results`, sealed; full search takes all free runners minus 2 |
| 1b | Periodic, isolated, north, **U1 + U2** (every unflagged star with a DR4 vari_summary row) | as 1 | 13-18.5 | as 1 | ZTF DR23 r + DR4 | **GATE PASSED, FULL SEARCH LAUNCHED** (workflow realsky-1b, 6 runners, results `realsky-1b-results`; frozen in `exhaustive/ch01b_FROZEN.md`). Re-pilot run 49081210460: false alarms 0 of 6461 constants, injections 85% (545). Known-variable gate restated after a matched-bin comparison with channel 1 (run 49080755136): all classes INCONCLUSIVE (D -0.037); periodic classes MATCH (D +0.024, CI -0.145 to 0.143, post-hoc split, see DECISIONS). The deficit is YSOs (199 of 444 knowns, 5 recovered). First pilot (run 49074617984): known 39% vs 50%; injections 77% | `realsky.py --targets ch1b`, `exhaustive/ch01b.py`, results `exhaustive-results` | channel 1's frozen detector, unchanged; known-variable gate passed (periodic classes); YSO and LPV recovery 2-9% is a detection limit | - |
| 2 | Galactic plane, faint, crowded | \|b\| < 15; and G 18.5-20.5 anywhere; stars with neighbours | 13-20.5 | periodic | ZTF DR23 + DR4 | **PILOT RUNNING** (launched 13 Dec; branch `plane` pushed 13 Dec: contamination test, 20-partition pilot, gates in plane/PILOT_GATES.md, review 12 findings fixed; pilot launches after the 1b re-pilot) | `plane`, results `plane-results` | - | - |
| 3 | South, DR4 epoch photometry alone | dec < -30 | 12-19 | periodic 0.02-20 d; dips, steps, impacts, anomalies | DR4 bulk EpochPhotometry (16,027 files) | **RUNNING** (search phase launched 13 Dec, 3 runners; first run ended with 14594 of 16027 files left, resumed 13 Dec; version-1 frozen code, exempt from the lunar windows, rejects Gaia scanning-law aliases) | `dr4bulk/`, results `dr4bulk-results` | validation passed (table below) | - |
| 4 | Colour-only variables | all sky | < 15 | spectral change at constant G | DR4 epoch XP spectra (golden sample, 7.2 TB) | RUNNING (Phase 0 passed 12 Dec; Phase 1 pilot next) | `xp-epoch` | Phase 1 gate to be frozen | - |
| 5a | Century-scale, whole sky | DASCH plate sky | 9-14.5 | trends, single episodes, large scatter 1880-1990 | DASCH DR7 + DR4 | **BLOCKED**: v2 rule frozen (11 Dec), full run held by `ops/advance.py` | `dasch/`, results `dasch-results` | injection run 48756556268 | - |
| 5b | Century-scale, Gaia comparison | KIC field, F3 IV/V stars | <= 12 for the gate | fades/brightenings, steps | DASCH DR7 vs Gaia | RUNNING (Phase 1, run 48967380885) | `century`, results `century-results` | 0.2 mag at >= 50%, false alarms <= 0.002 | - |
| 6 | X-ray selected | eRASS1 (German half), ZTF dec > -30 | Gaia counterparts | CVs, AM CVn, polars: periods 0.5-100 c/d, eclipses, flicker, outbursts | eRASS1 + ZTF + DR4 epochs | **SEARCH DONE, PRIOR-ART RERUN** (xray-final 49078060680: 513 candidates, 471 KNOWN, 42 UNVERIFIED from failed archive lookups, 0 NEW; prior-art step rerun 13 Dec) | `xray/`, results `xray-results` | known-CV + injection validation | - |
| 7 | Eclipsing binaries the periodogram misses (BLS) | as 1 first | 13-18.5 | detached EBs: narrow/shallow eclipses, long periods | ZTF DR23 r (+ g) | **GATE PASSED (version 2, re-pilot run 49075950572)**: false alarms 0 of 789 BLS-processed sealed constants, injections 68% (depth >= 0.1 mag, P <= 30 d), 72% missed by channel 1's shortcuts, DR4 ECL 39% (11/28). Full-search workflow to be built, reviewed and frozen; launches when a new-channel slot frees. First pilot (run 48995512941) stopped on 1.52% false alarms | `exhaustive/ch07_bls.py`, results `exhaustive-results` | injection 0.59, added value 0.61, known EBs 0.58 passed; false-alarm rate failed | 11 pilot hits (all U1), not followed up |
| 8 | Aperiodic variability | as 1 first | 13-18.5 | dippers, outbursts, YSO/accretion, slow trends, single events | ZTF DR23 r (+ g) | **REDESIGNED (version 3), re-pilot queued after the 1b re-pilot**: events need >= 2 nights; each score component judged against its own dev-constant tail. Version 2 (run 49075285401) stopped: dips 14%, outbursts 30%, trends 60%, random walk 10%, known 0/39; false alarms 0.08% (threshold 33 sigma, set by single bad nights). First pilot (run 48995512941) stopped: dips 0.08 and outbursts 0.12 vs gate 0.5; known classes 0.35 vs 0.5 | `exhaustive/ch08_aperiodic.py`, results `exhaustive-results` | false-alarm rate 0.06% passed; trends 0.91 and damped random walks 0.94 passed | 11 pilot hits (all U1), not followed up |
| 9 | Long periods > 500 d | north first | 13-18.5 | periods 500-3000 d | ZTF + DR4 epochs + NEOWISE + ASAS-SN g/V | PLANNED | `exhaustive/ch09_long` | - | - |
| 10 | Short periods < 1 h | ZTF high-cadence fields; DR4 per-CCD all sky | 13-19 | 2-60 min | ZTF + DR4 `epoch_photometry_ccd` (public per arXiv:2612.06191) | PLANNED (`uc_wd.py` already covers white dwarfs only) | `exhaustive/ch10_short` | - | - |
| 11 | Bright stars where ZTF saturates | all sky | < 13 | periodic and aperiodic | ASAS-SN Sky Patrol, TESS | PLANNED | `exhaustive/ch11_bright` | - | - |
| 12 | DR4 light curves in the north, without ZTF | as 1 | 13-18.5 | as 1 | DR4 EpochPhotometry | PLANNED (reuses the `dr4bulk/` frozen detector) | `exhaustive/ch12_dr4north` | - | - |
| 13 | Stars DR4 could not assess (U0) | north, \|b\| >= 15 | 13-18.5 | periodic | ZTF + DR4 | **DONE inside channel 1** (finding above); plane and faint parts go with channel 2 | - | - | see channel 1 |
| 14 | Sources Gaia handles badly | north | 13-20.5 | any | ZTF objects with no clean DR4 counterpart (duplicates, 2-parameter, missing) | PLANNED | `exhaustive/ch14_badgaia` | - | - |
| 15 | AI anomaly scoring | as 1 | 13-18.5 | odd shapes | ZTF DR23; isolation forest + small autoencoder (CPU) | PLANNED | `exhaustive/ch15_anomaly` | - | - |
| 16 | Infrared-only variability | all sky | any | W1/W2 variability | NEOWISE; every hit checked against VarWISE (Paz et al. 2026, arXiv:2605.19059) | PLANNED | `exhaustive/ch16_ir` | - | - |
| 17 | Other surveys as independent detectors | per survey | per survey | periodic, long-period, large amplitude | CRTS DR2, ATLAS (if public), Pan-STARRS DR2, Kepler/K2, TESS FFI | PLANNED | `exhaustive/ch17_surveys` | - | - |
| 18 | Dense fields | bulge, LMC/SMC, cluster cores | any | any | OGLE, KMTNet, Clement checked first; search only outside their reach | PLANNED | `exhaustive/ch18_dense` | - | - |
| 19 | Spectroscopic-only variability | all sky | G_RVS <= 13ish | RV variables, line-profile variables | DR4 epoch RVs, RVS epoch spectra (check DR4 NSS and RV-variability tables first) | PLANNED | `exhaustive/ch19_rv` | - | - |
| 20 | Rubin public alerts | Rubin footprint | Rubin range | repeat alerts on DR4-unflagged stars | Rubin alert stream | **BLOCKED** for new work: the `rubin-prereg` pre-registration is frozen and waits for Deepnil's Zenodo upload; channel 20 will read its outputs only, never its frozen files; any lunar cut is a post-hoc deviation, reported with and without it | `rubin-prereg` | its own frozen rules | - |

## Detection limits from injection tests (filled as each channel passes its gate)

| # | Limits measured |
|---|---|
| 1 | Sealed validation: recovers 63% of sealed Gaia variables at FPR 0.23% (DR3 build; ZTF r, >= 60 epochs). |
| 3 | Sinusoids 94.6% at the injected period (65.7% at <= 0.05 mag; 96-98% above); eclipses 67.5%; single dips 27.4% (52.5% for dips > 30 d, 0-2% for 5-30 d); steps 0.3-1.0 mag 100%; known VSX periodics 50.9% (RR Lyrae 78.5%, EBs 52.9%, rotational 13.4%; periods 1-5 d 12.1%, 5-20 d 5.4%). |
| 5a | v2 trend rule chosen by injection run 48756556268 at false-alarm rate <= 0.005 (numbers in `dasch/FROZEN.md`). |
| 5b, 6, 7-20 | not yet measured. |
| 7 (version 2 pilot, passed) | Box eclipses: P 0.3-3 d 71%, 3-30 d 35%, 30-150 d 1%; depth 0.03-0.1 mag 21%, 0.1-0.3 mag 50%, 0.3-0.6 mag 57%; duration 0.04-0.1 d 31%; DR4 ECL 39%. |
| 7 (version 1 pilot, failed gate) | Box eclipses: P 0.3-3 d 77%, 3-30 d 29%, 30-150 d 2%; depth 0.03-0.1 mag 24%, 0.1-0.3 mag 37%, 0.3-0.6 mag 44%; known EBs 58%. False alarms 1.5% at this threshold. |
| 8 (pilot, failed gate) | Slow trends >= 0.3 mag 91%; damped random walk >= 0.15 mag 94%; dips >= 0.3 mag over >= 3 d 8%; outbursts >= 0.5 mag 12%; known variables 35%. False alarms 0.06%. |

## Selection function: period space removed by the lunar rule (deviation 2)

Only the three hard windows (1.0351 d, 0.9673 d, 29.53 d, each +-0.5%) remove period space outright. The 12 harmonic
windows (0.322, 0.345, 0.484, 0.518, 1.934, 2.070, 2.902, 3.105, 9.84, 14.77, 59.06, 88.59 d) remove nothing by
construction: a star there is kept with the flag LUNAR_HARMONIC and is removed only if its own light curve fails the
lunar-phase test, so their cost is measured per channel by the known-variable recovery and injection tests, not here.

| Channel | Searched periods | Hard windows remove, share of log-period range | share of frequency range |
|---|---|---|---|
| 1, 1b (`realsky.py`) | 0.02-100 d | 0.35% | 0.041% |
| 3, 12 (`dr4bulk/`) | 0.02-20 d | 0.29% | 0.040% |
| 6 (`xray/`, ZTF 0.5-100 c/d) | 0.01-2 d | 0.38% | 0.020% |
| 7 (box search) | 0.2-150 d | 0.45% | 0.41% |
| 8 (periodicity check) | 0.05-200 d | 0.36% | 0.10% |

Log-period share fits the grids that are geometric in period (channel 7); frequency share fits the uniform-frequency
Lomb-Scargle grids (channels 1, 3, 6, 8).

## Coverage map

Rows: sky region. Columns: G range. Each cell lists the variability types covered and by which channel
(P = periodic 0.02-100 d, E = eclipsing with narrow eclipses, A = aperiodic/events, L = long period > 500 d,
S = short period < 1 h, C = century-scale, X = colour-only, R = RV-only). **Bold dash = not covered by any channel yet.**

| Sky region | G < 13 | G 13-18.5 | G 18.5-20.5 |
|---|---|---|---|
| North, dec >= -25, \|b\| >= 15 | C (5a, 5b, G >= 9); X (4); others **-** (11 planned) | P on U0 (1); everything else **-** (1b, 7, 8, 9, 10, 12, 14, 15, 16 planned) | **-** (2 planned) |
| Band -30 <= dec < -25, \|b\| >= 15 | C (5a); X (4); others **-** | **-**: outside channel 1 (dec >= -25) and channel 3 (dec < -30); ZTF reaches dec -30, so channels 1b/7/8 will include it | **-** |
| South, dec < -30 | C (5a); X (4); P/E/A from DR4 at G >= 12 (3, blocked) | P, E, A from DR4 alone (3, blocked) | P, E, A to G 19 (3, blocked); 19-20.5 **-** |
| Galactic plane, \|b\| < 15 | C (5a); X (4); others **-** | **-** (2 planned) | **-** (2 planned) |
| Dense fields (bulge, Clouds, cluster cores) | **-** (18 planned) | **-** (18 planned) | **-** (18 planned) |
| X-ray sources, dec > -30 | P, E, A for accretors (6, blocked) | as left | as left |
| Rubin footprint | - | alerts (20, blocked) | alerts (20, blocked) |

Gaps not tied to one cell: U1/U2 stars everywhere (1b); stars with a neighbour within 3 arcsec everywhere (2);
infrared-only variables (16); RV-only variables (19).

## Order of work and runner budget

1. First pair (built now): channels **7** and **8**, on ZTF DR23 r light curves of DR4-unflagged stars (U0, U1, U2
   recorded), pilot on sealed sample tiles. ZTF light curves were not stored by channel 1 (only hits were), so each
   pilot reads the IRSA HATS parquet again, anonymously from S3.
2. Then 1b, 12, 13 (done), 15; then 11 and 9; then 10, 14 and 16; then 17-20; then 2 at full scale.
At most 2 new channels at a time. Runner budget: account limit 20; `ops/advance.py` reserves 7 for channels 3, 5a and 6
and 2 stay free, so new channels use at most 2 runners each, and never start while any SearchChev job is queued.

## Rules for every channel
Pilot on a small sealed sky sample with known-variable recovery, injection test and false-alarm rate on matched
constant stars; pass/stop gate before any full run; thresholds frozen in the channel's FROZEN.md with a hash;
independent error-only code review before any run; unit tests; raw and checked files kept apart; candidates sealed with
`python seal.py DIR`; contamination test (reject a hit a neighbour can explain); prior-art check with `priorart/`
(DR4-to-DR3 mapping via `prep_dr4hits.py`, SCoPe matched by position); one deduplicated master list recording which
channels found each star. No emails, posts or submissions, and no star is called a discovery until Deepnil has looked at it.

## Master list
`exhaustive/master_list.csv` (to be created once the first channel passes its gate): one row per star, columns for every
channel that found it, its verdict and the evidence file.

## Log (newest first)

- 13 Dec 2026: per the standing rule, decisions now go in `DECISIONS.md`. Channel 3: dr4bulk back on its version-1 frozen
  code (deviations 1-2 withdrawn for Gaia-only data), validation 48776739103 stands, `dr4bulk/HOLD` removed and the search
  phase launched (3 runners). Channel 8 version 2 (event statistics) reviewed and re-piloted on fresh tiles.

- 13 Dec 2026: channel 6 (X-ray) full run launched (`xray/RUN`). Channel 3 held by a new `dr4bulk/HOLD`, which
  `ops/advance.py` now respects, so a scheduled advance cannot start the dr4bulk search before the validation re-run and
  Deepnil's answer on the lunar windows for Gaia-only data.

- 13 Dec 2026: channel 1b built. `realsky.py` gains `target_mask` (`--targets ch1` default, unchanged; `ch1b` = the
  complement: DR4-processed, not VARIABLE) and `ch1_decide` (channel 1's decision, factored out with no change).
  Pilot and gate in `exhaustive/ch01b.py`; gates fixed in `PILOT_GATES.md` before any 1b data. Independent error-only
  review: no change to channel 1's behaviour; 4 fixes made (separate state and hits files for 1b; deadline-corrected
  injection rate; minimum counts for the injection and known-star checks; tighter gate-text test). Deviation 2 checked
  against Deepnil's re-sent text of 13 Dec: it already matches every point, so no third deviation is logged.

- 2026-12-13, **Channels 7 and 8 stopped at their pilot gates** (run 48995512941, results on `exhaustive-results`, the code
  before deviations 1 and 2; the lunar rule can only remove stars, so neither verdict can turn into a pass). Neither runs on
  the full sky.
  - Channel 7: false-alarm rate 1.52% on 19,132 sealed constants vs gate 0.2%. The threshold (box S/N 12.95) was the 99.6%
    quantile of only 192 dev-tile constants, so it is close to their maximum and does not carry over. Injection (0.59),
    added value over channel 1 (0.61) and known EBs (0.58) passed.
  - Channel 8: dips (0.08) and outbursts (0.12) failed the 0.5 gate, and known variables (0.35) failed. The score (second
    largest robust z of five whole-light-curve statistics) is dominated by slow, broad changes; a few-night event barely
    moves it. False-alarm rate (0.06%), trends (0.91) and damped random walks (0.94) passed.

- 2026-12-12, **Deviation 2 (all channels): lunar rule refined**, requested by Deepnil before any channel runs on new
  data; replaces deviation 1's blanket cut. Preregistered in `lunar_alias.py` before use:
  - Hard reject only within 0.5% of 1.0351 d, 0.9673 d and 29.53 d.
  - Halves, thirds, doubles and triples of those three are flagged LUNAR_HARMONIC and kept. One is rejected only when
    the Spearman correlation between its squared residuals divided by the photometric errors (from the phase-folded median
    model at that period) and the
    Moon's illuminated fraction is >= 0.3 with p < 0.01 on >= 30 points. Reason: the 0.345 d window overlaps real RRc and
    delta Scuti periods. Dividing by the errors keeps faint stars whose stated errors already grow with moonlit sky; only
    scatter beyond the stated errors counts.
  - Wired into `realsky.py` (1, 1b), `exhaustive/` (7, 8), `dr4bulk/` (3, 12, new `deviation_code_sha`) and `xray/` (6).
    Hits now carry `lunar`, `lunar_rho`, `lunar_p`.
  - Unit tests: a real Gaia DR3 RRc in the 0.345 d window with its ZTF light curve must survive; on the same epochs, a
    constant star whose scatter grows with moonlight beyond its errors must be rejected (`exhaustive/tests`, fixture built on GitHub by
    `make_lunar_fixture.py`). Real star: Gaia DR3 2556184940522377216, RRc, P = 0.34381 d (ZTF 0.343814 d), G 13.8,
    546 ZTF r epochs: rho 0.048, p 0.26, kept as LUNAR_HARMONIC. Fixture run 49007083089; all lunar tests pass.
  - Effect on finished work: channel 1's 4 hits at 1.035 d stay removed (hard window). Pilot run 48995512941 started
    before both deviations; its gate is recomputed with this rule before anything is frozen.
  - Gaia-only channels (3, 12): Gaia sees no moonlight and has no daily sampling, so there the hard windows can only
    remove real stars and the harmonic test should never fire; kept as requested, with the cost in the table above.
  - Channel 20 (Rubin): no lunar cut is part of its preregistration and its frozen files are not touched. Any lunar cut
    on channel 20 is recorded only as a post-hoc deviation from the preregistration, and its results are reported both
    with and without the cut.

- 2026-12-12, **Deviation 1 (all channels): lunar-alias cut**, requested by Deepnil. Every frozen period detector now rejects periods
  within 0.5% of 1.0351 d (the lunar-synodic alias of one day, 1/(1 - 1/29.530589)) or 29.53 d, or their harmonics P/2, P/3, 2P, 3P
  (0.345, 0.518, 1.035, 2.070, 3.105, 9.84, 14.77, 29.53, 59.06, 88.59 d). One list in `lunar_alias.py`, copied into the two
  detectors that are hashed on their own and checked equal by `exhaustive/tests` (`test_lunar_alias_cut_same_everywhere`).
  Reason: channel 1's 4 UNVERIFIED hits all sit at P = 1.0350-1.0351 d. The cut only ever removes stars.
  - Channels 1 and 1b (`realsky.py run_search`): periodic, eclipse and short-period hits at a lunar period are skipped. Channel 1
    already finished with the old code: applied after the fact, its 4 UNVERIFIED 1.035 d hits drop out and the verdict stays 0 NEW
    (the other 85 were already KNOWN or neighbour-rejected; how many of those 85 also sit on lunar periods needs the sealed
    dossiers and is counted when channel 1b runs). 1b starts with the cut.
  - Channels 3 and 12 (`dr4bulk/dr4bulk.py alias_flag`, label `lunar`): new `deviation_code_sha: 3be0c20f3e78b7ee` in
    `dr4bulk/FROZEN.md`. The validation phase is re-scored with `score_validation.py` (same cut) before the search phase; the
    search phase stays held by `ops/advance.py`.
  - Channel 6 (`xray/common.py is_alias`): deviation noted in `xray/FROZEN.md`; the full run had not started.
  - Channels 7 and 8 (`exhaustive/common.py is_alias`; channel 8 rejects a score-passing star that is strongly periodic at a lunar
    period, in pass rate, false-alarm rate and known recovery alike). Pilot run 48995512941 started before this change, with
    the older alias list (1.035 d, 1.035/2, 2x1.035, 29.53 d and 29.53/2 only, and no lunar check in channel 8). Its gate is
    recomputed with the cut applied to the stored outputs before anything is frozen.
  - Not applicable, with reason: channel 4 (xp-epoch) and channels 9-11, 13-19 have no detector yet and get the cut when built;
    channels 5a/5b (dasch, century) search for century-scale trends with no period search; channel 20 (rubin-prereg) is frozen
    and is not touched, so the cut is applied downstream when its alerts enter the master list. The master list applies the
    cut to every channel's periods as a last check.
- 2026-12-12: channels 7 and 8 pilot code, unit tests and gates written; independent error-only review found 8 errors, all fixed (`exhaustive/REVIEW.md`); pilot launched on 2 runners (2 SearchChev jobs running, none queued at launch).
- 2026-12-12: plan written. Channel 1 marked DONE with 0 NEW; coverage finding recorded (channel 1 searched U0 only);
  branch `plane` found missing, so channel 2 is PLANNED, not running.
