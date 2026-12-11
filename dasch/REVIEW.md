# Independent code review (errors only)

## 2026-12-11, review of the trend-sensitivity change set (analysis.py, inject.py, worker.py, dasch.yml)
| # | Finding | Status |
|---|---|---|
| 1 | Sealed per-candidate light curves `lc/<source_id>.csv.age` still show candidate ids in their names | FIXED: packed into one `lc.tar` before sealing |
| 4 | Test-mode `lcs-shard*` artifacts (clean DASCH light curves of all stars, 3 days) are downloadable by signed-in users | ANSWERED: public DASCH photometry of every star in the field, no candidate flags; needed by the injection job |
| 7 | Full-mode results now go to full/pixels | ANSWERED: no full run has been published yet (branch holds pixels/ and tests/ only) |
| - | "binned" (v1) rule reproduces the old classify exactly; weighted fit, jackknife, inject.py holdout and false-alarm counts: no errors | — |

## 2026-12-11, review of the Gaia fallback (ARI TAP answered HTTP 500 to every query in run 48752535401)
| # | Finding | Status |
|---|---|---|
| 1 | Each gaia_pixel call would wait through the whole ARI retry loop before falling back (~7 min per pixel) | FIXED: after the first ARI failure the job reads the bulk files directly |
| 2 | Fallback inserted dr4bulk/ at the front of sys.path on every call | FIXED: appended once |
| - | Source-id bounds, file coverage (region cells tile the whole id range), columns, Actions imports, new test: no errors | — |

## 2026-12-11, review of the VSX lookup fix (KeyError 'max' on pixels 28865 and 26356 in run 48754435079)
| # | Finding | Status |
|---|---|---|
| 1 | A VizieR error given only as #-comment lines would read as an empty cone (known variables lost as controls) | FIXED: such a page raises and the next mirror / retry is used |
| - | Empty cones still return an empty table; the mirror and retry loop always ends; caller handles both | — |

## Review 3 (11 Dec 2026): freeze of v2 (TREND_METHOD, FROZEN.md v2, code-hash gate, code-tests.yml)
| # | Finding | Status |
|---|---|---|
| 1 | run_shard.evidence() still wrote the v1 binned slope for TREND candidates, which can be NaN or of opposite sign under the v2 rule | FIXED: writes the weighted slope, t, z and jackknife count when TREND_METHOD is not "binned"; test added |
| 2 | dasch_api.py and dasch_series.py also decide what a candidate is but were not hashed | FIXED: added to the hashed files (worker.py, test_core.py, FROZEN.md) |
| 3 | test_frozen_md_lists_code_sha also blocks test-mode runs after any change to hashed code | ANSWERED: intended; any post-freeze code change is logged as a deviation (QUALITY gate 3) |
| 4 | code-tests.yml path filter missed xray/FROZEN.md, which xray tests read | FIXED |
| 5 | code-tests.yml takes a runner on every code push | ANSWERED: pushes are timed so that at most 2 of our jobs run while realsky runs |
