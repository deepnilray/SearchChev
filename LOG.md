# SearchChev work log (dr4-engine)

One dated entry per step, verdict first. If an entry says a step is done, skip it.

## 2026-12-11 — setup and code changes (not yet run on Actions)

- DONE: read QUALITY.md (8 gates). No earlier LOG.md existed.
- DONE: cherry-picked from `wip-stopped-agents` only `dr4bulk/**`, `xray/**`, `.github/workflows/{dr4bulk,xray-run,xray-final}.yml`
  (`git checkout origin/wip-stopped-agents -- <paths>`). Nothing else taken; seal.py, priorart/dr4lc.py, dr4lc.yml untouched.
- DONE (Task 4): `priorart/verdict.py` verdict NEW_FLAG_ONLY (no published period, but a VSX / SIMBAD / ALeRCE / SNAD
  variability entry); new column `vsx_within_5as` (any VSX entry within 5 arcsec = known for VSX submissions); tests updated.
  Note: paper code (`paper/v2/make_numbers.py`, `figs_v2.py`, release scripts) counts `verdict.startswith('NEW')`, which would
  include NEW_FLAG_ONLY if re-run on new priorart output. Paper not edited (brief).
- DONE (Task 1): `dr4bulk/dr4bulk.py` completes stars that straddle bulk files (`complete_boundaries`, row groups found as in
  `p2_github.locate`); rows with non-positive or non-finite `g_flux_over_error` dropped. Unit tests added.
  Validation outputs: `runner.py` now writes `vsx_matches.csv.gz` (known VSX stars only) and seals every other per-file output
  with seal.py before commit; `score_validation.py` reads only the VSX matches. Workflow: 2 shards at a time; inject after shards.
- DONE (Task 2): `xray-run.yml` line 38 YAML fixed, light-curve shards max-parallel 2; `s3_lc.py` builds the southern id set
  once. The DR4 row-group fix is inherited from `dr4_prediction/p2_github.py` (`locate` returns all row groups; `to_long`
  drops non-positive flux_over_error). Candidate files are sealed before commit to `xray-results`; `zvar_in_xray.csv`
  (source_id, ra, dec, period) stays readable because zvar.yml reads it as `zvar/in_xray.csv`. xray-final reads the plaintext
  raw candidates from the `xray_raw` artifact of the last successful xray-run (deleted after use) and repeats the ZVAR check
  in-job, because zvar.yml seals its output.
- DONE (Task 3, diagnosis): why the 5 Dec DASCH test (tests/inject_47489964539.json) missed slow trends:
  1. `TREND_MIN_CHANGE = 0.3` mag over the data span (54-83 yr) makes a 0.3 mag/century trend fail by construction.
  2. The trend z-score uses the raw binned Theil-Sen slope with comparator scatter 0.06-0.47 mag/century, so `Z_CAND = 5`
     needs 0.7-2.4 mag/century; the per-(series, mag) noise floor is not the cause.
  3. 2-yr bins with fewer than 3 plates are dropped, which removes most of the sparse 1970-1990 lever arm.
  4. `sup_trend >= 2` series is met by only 0-6 % of stars.
  5. The old injector pooled all pixels into one field and injected about 1890, shifting the median and the bins.
  Fix candidates (`dasch/analysis.py`): weighted IRLS Huber slope with 2-yr cluster-robust errors, t-statistic gate,
  leave-one-series-out jackknife; the v1 rule stays the default (`TREND_METHOD = "binned"`) until the test picks one.
- DASCH selection rule, written before the test is run: among the methods in `inject.py` other than `w_t_rate_none`,
  keep those whose any-class false-alarm rate on un-injected dev-pixel stars (VSX-known excluded) is <= 0.005 (the v1
  baseline); pick the one with the highest mean trend recovery over amplitudes 0.3, 0.4, 0.6 mag/century (fade and brighten).
  Its holdout-pixel false-alarm rate must also be <= 0.005, else the next one is taken. Holdout pixels 16384, 26356, 33000
  (order.txt positions 0, 500, 1000) are only scored, never used to choose. Dev pixels: 28823, 28865, 14649, 1216.

## 2026-12-11 — independent review
- DONE: two fresh reviewer agents (errors only) on the whole change set and then on the fixes. Findings and answers in
  dr4bulk/REVIEW.md, xray/REVIEW.md, dasch/REVIEW.md. Deviation: zvar_in_xray.csv is sealed on xray-results (it lists every raw
  candidate); xray-final now runs the ZVAR check itself, so the copy to zvar/in_xray.csv is not needed.
- DONE: pushed bb09068; priorart-tests run 48752450681 passed (Task 4 on Actions).
- FAILED, no result: DASCH test run 48752535401 (generation 6). The ARI Gaia TAP answered HTTP 500 to every pixel query, so no
  pixel was analysed and the injection step had no input. Fix: dasch/catalogs.py falls back to the DR4 bulk GaiaSource files
  (reviewed, dasch/REVIEW.md). Re-run as generation 7 with the same pixels and the same pre-registered selection rule.
- PARTIAL, no result: DASCH test run 48754435079 (generation 7). The bulk Gaia fallback worked (pixel 1216 analysed), but the
  VizieR CfA mirror returned a non-table page, so parse_vsx failed (KeyError 'max') on pixels 28865 and 26356. Fix: VSX
  lookups try the IDIA mirror too and reject error pages (reviewed, dasch/REVIEW.md). Re-run as generation 8.
- DONE: DASCH test run 48756556268 (generation 8), all 7 pixels, `tests/inject_48756556268.json` on dasch-results.
  Pre-registered rule applied: eligible (dev any-class FA <= 0.005) are binned, w_slope_span_old, w_t_rate_old,
  w_slope_rate_w, w_t_rate_w (0.0043) and w_t_rate_jk (0.0036); highest mean recovery at 0.3/0.4/0.6 mag/century is
  w_t_rate_jk (0.164; w_t_rate_w 0.150); its holdout FA is 0.0028 (<= 0.005). Selected: w_t_rate_jk.
  Recovery (mean of fade and brighten) at 0.3 / 0.4 / 0.6 / 1.2 mag per century: holdout 43 / 59 / 79 / 96 % (v1 binned
  10 / 27 / 47 / 75 %); dev 8 / 14 / 27 / 65 % (v1 1 / 5 / 12 / 34 %). Holdout stars G < 12.5: 92 % at 0.3 mag.
  The dev set is dominated by the crowded bulge pixel 28823, where the comparator z gate removes most injected trends.
- DONE: dasch/FROZEN.md v2 (TREND_METHOD = w_t_rate_jk and its constants, frozen_code_sha, outputs and sealing); worker.py
  refuses a full run unless the code hash is listed; test_core checks the constants and the hash. New workflow
  code-tests.yml runs the dasch, dr4bulk and xray pytest suites on every code change (QUALITY gate 5).
- DONE: code-tests run 48776551000 passed (dasch, dr4bulk, xray suites) on 0cca713.
- STARTED: dr4bulk validation (150 validation files, 6 shards, at most 2 runners) beside the realsky run, by bumping
  dr4bulk/TRIGGER serial to 2. The search phase waits for realsky to finish and for dr4bulk/FROZEN.md.
- DONE: dr4bulk validation run 48776739103 (150 sealed validation files, 5.44 million southern stars with >= 40 epochs, 2 runners).
  Known VSX periodic variables in the design range: 50.9 % of 6230 recovered at the VSX period (or half/double), 1.3 %
  at a wrong period; RR Lyrae 78.5 %, eclipsing binaries 52.9 %, Cepheids 15/16, periods 0.2-1 d 70.7 %, 1-5 d 12.1 %,
  5-20 d 5.4 %. Injection on 3 files: sinusoids 94.6 % (96-98 % above 0.05 mag), eclipses 67.5 %, single dips 27.4 %
  (52.5 % longer than 30 d), steps 100 %, 1500 un-injected light curves gave no candidate and no event.
  The earlier plaintext 5 Dec validation outputs at the tip of dr4bulk-results were replaced by sealed ones (they remain
  in the branch history).
- DONE: dr4bulk/FROZEN.md v1 (frozen_code_sha 3e9d3de055e711b1, the code that ran the validation) and tests that check the
  hash and constants. Search phase not launched: realsky run 48722596046 still in progress.
- DONE: ops/advance.py launches and resumes the three searches only when the latest realsky run is completed and
  realsky-dr4-results holds 5233/5233 tiles (11 Dec 13:50 UTC: 4000/5233, run 48722596046 in progress). Dry run with the
  realsky gate skipped: it would set dr4bulk PHASE=search with max-parallel 3, DASCH mode full, and create xray/RUN.
  Later calls bump dr4bulk `serial` and DASCH `generation` when no run is active, stop bumping DASCH if a generation
  adds no pixels, and create xray/FINAL after a successful xray-run. Meant to be run every 6 h until all are done.

## 12 Dec 2026, 14:00 UTC: launch held, runners busy
Verdict: not launched. Realsky run 48946382853 completed and realsky-dr4-results holds 5233/5233 tiles, but SearchChev had 12 jobs running and 14 queued (priorart 48981406772, century-search 48967380885, sf-dr4 48981471103), so the account's 20 runners were full. ops/advance.py now also refuses when any SearchChev job is queued or when running jobs + 7 new would leave fewer than 2 runners free. Run it again once the prior-art and century runs have drained.

## 2026-12-12 — prior-art check of the DR4 real-sky hits; DR4 selection function
- VERDICT: no NEW star. Of 89 PASS hits: 30 rejected by the neighbour test, 19 KNOWN_PERIOD, 36 KNOWN_OTHER_PERIOD,
  4 UNVERIFIED, 0 NEW. DR4 selection function (run 48981471103): DR4 flags VARIABLE for 99.6 % (99.5-99.8) of the
  SCoPe-confirmed ZTF-detected periodic variables; the DR3 control on the same rows gives 76.9 % (paper: 77).
- Search state: realsky-dr4-results holds 5233/5233 tiles; no realsky run queued or in progress (last 48946382853, success).
- Hits: 89 PASS rows in 50 sealed + 19 plain dossiers (12 runs). All 89 have a DR3 counterpart in gaiadr4.dr3_neighbourhood
  (best = smallest angular_distance; median 0.14 mas, max 396 mas; 24 had two candidates). ARI TAP answered HTTP 500 all
  day; every query went to the ESA archive.
- Neighbour test (37 hits from runs <= 47566607167): 30 have another DR4 VARIABLE source within 2 arcsec -> rejected.
- Code (reviewed by one independent agent, errors only; 2 findings fixed: sf_dr4/FROZEN.md missing, SCoPe position match
  silently off without positions): priorart/prep_dr4hits.py, finalize_dr4hits.py, tests/test_dr4hits.py; sources.py
  radii 10 arcsec (VSX 5; was 5 / ALeRCE 3 / ZVAR 2), DR4 ids used as given, ARI->ESA fallback; scopecheck/idx.py
  position match (10 arcsec); zvar_check.py per-file radius; dr4lc.py uses the given DR4 id. Deviation: the new radii
  apply to every future run_check input (old outputs unchanged). priorart.yml SCoPe matrix max-parallel 12 -> 8.
- Runs: priorart 48981406772 (59 stars; viz_all_index failed for all 59 with HTTP 403 from both VizieR mirrors, so a star
  with no period elsewhere is UNVERIFIED), zvar-check 48981406758 (10 arcsec: 13 match, 41 other period, 5 none),
  dr4-lightcurve-check 48981406771 (50 no significant power at our period, 9 too few epochs).
- The 4 UNVERIFIED hits all have P = 1.0350-1.0351 d, the lunar-synodic alias of 1 d (1/(1-1/29.53)); probably artefacts.
- Files: priorart/dr4hits_raw.csv.age (BEFORE, all 89), priorart/dr4hits_checked.csv.age (AFTER), in_dr4hits.csv inputs.
- DR4 selection function: plan in sf_dr4/FROZEN.md (frozen before the run; detector rows of sf-rerun reused, only the
  flag replaced). Outputs on branch sf-dr4-results (sf_dr4_summary.json, sf_dr4_bins.csv, dr4flags.csv). DR4 C (SCoPe both
  sides) by S/N 5-8 / 8-12 / 12-20 / >=20: 99.3 / 99.7 / 99.8 / 99.8 %; by period all bins 99.1-100 %; by G 99.4-100 %.
  Transitions: 2645 DR3-quiet detections are DR4 VARIABLE, 4 DR3-flagged are not. Not measured: the DR4 VARIABLE rate
  among all stars (a high base rate would make a high C less informative; 30/37 neighbour-tested hits had a VARIABLE
  neighbour within 2 arcsec).
