# Gaia DR4 selection function — frozen plan (v1, 12 Dec 2026, before any DR4 flag was looked up)

frozen_code_sha256: 3f1db7cf6829df0a66a8f970b47b3413da0d238e8c32bd469f39219558336218

Question: for what fraction of ZTF-detectable periodic variables did Gaia DR4 publish a variability result
(phot_variable_flag = VARIABLE)? Same measurement as the DR3 number in paper/mnras/searchchev_mnras.tex (section sf, 77 per cent).

- Partitions: the same 280 (freeze/denominator_tiles.json). All 280 are done on branch sf-rerun; the script stops otherwise.
- Detector and stars: the frozen detector rows of sfrerun.py on branch sf-rerun (same isolation, pre-filter, alias cut,
  classifier gate det_clf, RUWE < 1.4 DR3 targets). The detector reads no Gaia variability flag, so its per-star output does
  not depend on DR3 vs DR4 and is not re-run; only the group label is replaced. (Deviation from a literal re-run, recorded here
  before the run: it uses 1 runner instead of 10 for about a day and gives identical detector output.)
- DR4 label: a star is DR4-flagged if its best DR4 counterpart in gaiadr4.dr3_neighbourhood (smallest angular_distance) has
  phot_variable_flag = 'VARIABLE'. A star with no DR4 counterpart counts as DR4-quiet (headline) and is dropped in the
  variant dr4_matched_only.
- Reference: SCoPe (branch scope-sf, 24/24 bundles); SCoPe-confirmed = any light curve with vnv_xgb or vnv_dnn >= 0.8.
- Non-stellar: rows with DR3 class AGN or GALAXY removed (as in DR3), and rows whose DR4 phot_variable_best_class contains AGN or GALAX.
- Statistic: C = N_flagged / (N_flagged + N_quiet), counting every detection (all) and SCoPe-confirmed on both sides (sc, headline);
  95 per cent intervals from 2,000 bootstrap resamples over partitions, seed 20261128; bins (>= 30 stars) in ZTF S/N
  (amp_over_err 5, 8, 12, 20, inf), period (9 log edges 0.05-500 d), amplitude (0, .05, .1, .2, .4, 10 mag), G (13-18.5).
- Variants reported: dr3_control (must reproduce the DR3 paper value; if it does not, the DR4 number is not reported),
  dr4 (headline), dr4_matched_only, dr3_or_dr4; DR3->DR4 flag transitions.
- The 'supported' count of the DR3 paper is not repeated (its vetting exists only for DR3-quiet stars).
- TAP: ARI Heidelberg, ESA Gaia archive on failure. Workflow .github/workflows/sf-dr4.yml (1 runner), outputs on branch sf-dr4-results.
- Review: independent error review on 12 Dec 2026 (two findings: this file was missing; SCoPe position match silently off
  without positions; both fixed before the run).
