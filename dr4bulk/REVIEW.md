# Independent code review (errors only)

## 2026-12-11, review of the dr4-engine change set (boundary reader, sealing, validation scoring, workflow limits)
Two fresh reviewer agents, errors only. Every finding fixed or answered before any of this code runs on Actions.

| # | Finding | Status |
|---|---|---|
| 1 | Sealed per-candidate files `lc_<source_id>.npz.age` still show candidate ids in their names | FIXED: runner.pack_lcs puts them in one `lc_candidates.tar` before sealing |
| 5 | In validation, a boundary star whose earlier neighbour is a search file (not processed in this phase) was analysed by no file | FIXED: `dr4bulk.PROCESSED` = files of the current phase; unit test added |
| 6 | A file left with no epochs after boundary completion crashed on `sidv.min()` | FIXED: early return with done.json; finish_outputs tolerates a missing allstats |
| 5b | Stars owned by a file that ends in failed/ are not analysed | ANSWERED: failures are listed under failed/ and reported; such files are rerun before the search is called complete |
| - | Re-review of the fixes: no errors in dr4bulk.py / runner.py | — |

Plaintext from the 5 Dec validation run stays in the branch history (no force-push); the branch tip now holds sealed files only.
