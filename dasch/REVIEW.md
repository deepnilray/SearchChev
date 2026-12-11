# Independent code review (errors only)

## 2026-12-11, review of the trend-sensitivity change set (analysis.py, inject.py, worker.py, dasch.yml)
| # | Finding | Status |
|---|---|---|
| 1 | Sealed per-candidate light curves `lc/<source_id>.csv.age` still show candidate ids in their names | FIXED: packed into one `lc.tar` before sealing |
| 4 | Test-mode `lcs-shard*` artifacts (clean DASCH light curves of all stars, 3 days) are downloadable by signed-in users | ANSWERED: public DASCH photometry of every star in the field, no candidate flags; needed by the injection job |
| 7 | Full-mode results now go to full/pixels | ANSWERED: no full run has been published yet (branch holds pixels/ and tests/ only) |
| - | "binned" (v1) rule reproduces the old classify exactly; weighted fit, jackknife, inject.py holdout and false-alarm counts: no errors | — |
