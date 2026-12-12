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

