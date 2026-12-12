# Independent review (QUALITY.md gate 4)

Reviewer: a fresh Claude Opus session with no part in writing the code, asked to look for errors only, 2026-12-12,
before any code ran on GitHub Actions. Files: core.py, build.py, merge.py, footprint.py, score.py,
fetch_alerts.py, tests/test_core.py, .github/workflows/rubin-prereg.yml, FROZEN.md.

Checked and found correct: heliocentric-to-geocentric sign (geocentric 7.9 min earlier for RA 120, Dec +20 in
January) and its exact inverse in predict_mag; TAI = UTC + 37 s and the window MJDs; event-time sigma (numerical
gradient stable over 1e-3..1e-1 steps, within 6 % of a 300-draw Monte Carlo); scoring sign convention; proper
motion; Wilson intervals; visit_times; score aggregation; control pairing; identical tile selection in both shards.

| # | Finding | Action |
|---|---------|--------|
| 1 | backtest_z returned z = 0 when the shift minimum hit the grid edge or the curvature was <= 0, pulling f down | Fixed: returns None |
| 2 | ECL periods doubled whenever the secondary was < 10 % of the primary (P x 2 for detached EAs) | Fixed: double only if the odd and even minima differ in depth; two tests added |
| 3 | Truncated TAP results passed silently | Fixed: async queries, OVERFLOW raises and retries |
| 4 | Back-test extrapolated 0.5 yr, real predictions 1-2 yr | Fixed: fit before t_end - 730 d, test on last 365 d |
| 5 | ZTF HMJD time scale (UTC vs TDB, 69 s) | Stated in FROZEN.md; 69 s is near the 60 s sigma floor |
| 6 | LPV sign depends on Rubin's template phase | Primary result excludes LPV; LPV reported by class only |
| 7 | Controls could carry a non-mapped Gaia class | Fixed: no DR4 class of any kind, not SearchChev |
| 8 | FROZEN.md said nearest ZTF object, code takes best-sampled | Text fixed |
| 9 | Only part0 of a HATS tile was read | Fixed: all parquet parts |
| 10 | Footprint paging could stop before 30 days | Flagged as truncated; build then ignores the footprint |
| 11 | Adapter could fall back to a science-flux column; few neighbours | Fixed: difference-flux names only; 15 neighbours, pages of 1000 |
| 12 | f = 3 fallback not stated; empty frames crashed merge | Stated in FROZEN.md; guards added |
| 13 | RR model maximum about 5 min off a sawtooth cusp | Noted; small against windows of about an hour |
| - | median r = 20.5 fell outside the last bin | Fixed |

After the fixes: 13 unit tests pass locally; they run again in Actions before the build.

## After the first Actions run (2026-12-12)
- build.py crashed on every tile: 1,065 SearchChev catalogue rows have no position, and NaN coordinates break the
  sky match. Fixed: position match where there is one, identical source_id otherwise. Checked with a synthetic
  tile run end to end through build.process_tile and merge.main (mocked Gaia and ZTF inputs).
- The footprint probe returned a failure; its summary is now printed in the job log.
- First full build: 2,411 variables, 2,400 controls, 80 tiles. The ECL timing factor came out 19 because 508 of
  1,639 eclipsing binaries switched period alias between the early and the full fit and noisy folds (theta > 0.25)
  had large shifts; no ECL event qualified. Added the eligibility cut in merge.py (period agreement 0.1 %,
  theta <= 0.25) and recalibrated on eligible stars only. ZTF data only; no alert was read.
