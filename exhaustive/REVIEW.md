# Independent error-only review of the channel 7 and 8 pilot (12 Dec 2026, before any run)

Reviewer: one independent agent with no stake in the results, reading code only. 8 findings, all fixed before the first run.

| # | Finding | Fix |
|---|---|---|
| 1 | BLS durations up to 0.32 d exceeded the 0.2 d minimum period, so astropy raised on every call | each duration searched only on periods with duration < 0.2 P (ch07_bls.bls) |
| 2 | `passes` read `period` from an error dict (KeyError after hours of work) | `passes` and the injection check test for errors first |
| 3 | false-alarm denominator counted constants that were never processed (bias towards PASS) | denominator only from processed constants; undefined rate fails the check |
| 4 | known-ECL rate counted unprocessed stars as misses | rate = prefilter count x processed pass fraction / all known; undefined fails the check |
| 5 | regex class match let "CV" match labels such as ACV/CP/MCP | exact class names, as `realsky.ZTF_VISIBLE` |
| 6 | `features` and `periodic_flag` unguarded in the main process | wrapped; a failure gives ch1_shortcut False / periodic None |
| 7 | an all-NaN statistic in a reference bin produced NaN z that sorted first, breaking "two statistics agree" | empty statistics skipped; NaN z set to -inf before sorting |
| 8 | empty injection or reference frames crashed | frames built with explicit columns; empty dev reference stops with a reason |

## Review 2: lunar-alias cut (deviation 1, 12 Dec 2026)

Independent error-only review of the cut in `lunar_alias.py`, `exhaustive/`, `realsky.py`, `dr4bulk/` and `xray/`: no blocking
bugs. One gap fixed: the channel 7 and 8 `code_sha` now also hashes `lunar_alias.py`. Checked: the three alias lists agree, every
test case holds, old alias assertions still hold, `deviation_code_sha` 3be0c20f3e78b7ee matches `dr4bulk.py` + `events.py`.
The realsky short-period channel (20 min to 2.4 h) can never hit the cut, since the shortest lunar alias is 0.345 d.

## Review 3: lunar rule refined (deviation 2, 12 Dec 2026)

Independent error-only review. Fixed: the code-tests step still called the old function; xray ZTF times are JD (now
converted inside `lunar_alias`); the fixture workflow now runs the lunar tests before it commits; residuals are divided
by the photometric errors so faint stars whose stated errors grow with moonlight are not rejected; `realsky.py` writes
hits in one fixed column order; the fixture builder skips a star whose light curve fails to download. Checked: copy block
and hash, statistics edge cases, test cases (artefact rejected at every n >= 150 in 200 simulated seeds, lowest rho 0.32;
moon-independent noise never above rho 0.23).


# Review of channel 1b pilot version 2 and channel 8 version 3 (13 Dec 2026, before either run)

Reviewer: one independent agent, code only. Confirmed: realsky.ch1_stage gives the same decision and hit dict as the
old ch1_decide for every input; tile sets disjoint; channel 7's running re-pilot unaffected (pinned commit, tiles_v2).

| # | Finding | Fix |
|---|---|---|
| 1 | 1b false-alarm gate could pass with very few constants actually run through the detector | gate also needs >= 100 processed survivors (`fpr_min_processed`, stricter only) |
| 2 | 1b known diagnostics counted cap/deadline skips inconsistently, biasing per-class rates low | `_kd_rate`: cheap-cut fraction x hit fraction among processed survivors, as `known_rate` |
| 3 | `detect` kept tile-order rows when the deadline cut it short | survivors always shuffled (seeded) before the cap and the deadline |
| 4 | report field `constants_processed` held the evaluated count | split into `constants_evaluated` and `constants_processed` |
| 5 | `exceed()` could rise slightly at the grid/exact-tail junction | floor of len(top)/n below the exact tail; monotonicity tested at n = 201, 1001, 3333 |
| 6 | weak tests (nights_in, monotonicity, diagnostics) | strengthened; ch1_stage equivalence checked by the reviewer (needs the frozen model) |
| minor | `nights_covered` counted epochs with non-finite magnitudes | counts usable epochs only |
