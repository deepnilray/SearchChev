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
