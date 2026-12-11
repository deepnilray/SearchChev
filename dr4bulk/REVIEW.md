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

## Review 3 (11 Dec 2026): FROZEN.md v1 and the frozen-file tests
| # | Finding | Status |
|---|---|---|
| 1-4 | FROZEN.md text: anomaly cap is 5 per file (not 10); rare events run only on stars with no neighbour within 3 arcsec and are capped at 50/50/50/5; allstats is written in validation only; region cells reach (not lie) south of dec -30 | FIXED in FROZEN.md |
| 5 | The 5 arcsec neighbour check sees only GaiaSource rows in the file's own source_id range, so neighbours across a HEALPix cell edge are missed | ANSWERED: recorded as a known gap in FROZEN.md; fixing it changes the hash and needs a new validation |
| 6-11 | Wording of numbers: stars counted are those with >= 40 epochs; sine bins 91-97 % over 0.03-20 d; steps 0.3-1.0 mag; dips of 5-30 d recovered 0-2 %; 750-3000 injections; about 1500 files per run | FIXED in FROZEN.md and LOG.md |
| 12 | Constants regex fragile (trailing full stop, name prefixes) | FIXED: word boundary and strict number pattern |
| note | "Recovered" in the VSX table means the light-curve cuts only | FIXED: stated in FROZEN.md |
