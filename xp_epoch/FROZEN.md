# xp_epoch: frozen plan

Status 2026-12-12: no full-search plan is frozen. The Phase 1 pilot (run 49030461020) failed all three pass criteria
that were fixed before it ran (xp_epoch/LOG.md), so the full G<15 search and Phase 2 do not start on this method.

## Pilot numbers (xp_epoch/pilot/out/pilot_report.json, from xp_epoch/pilot/analyse.py)
| quantity | value | criterion |
|---|---|---|
| known Be stars analysed | 1,960 (SIMBAD Be* with a DR3 id, G<15) | 5,000 planned; SIMBAD has 2,278 |
| Be stars with flat G (not flagged VARIABLE) | 414 (21%) | |
| flat-G Be stars flagged spectrally variable | 26 / 414 = 6.3% | >= 10%: fail |
| false-alarm rate, matched constants | 28 / 1,075 = 2.6% | <= 1%: fail |
| false-alarm rate, all constants | 829 / 16,355 = 5.1% | |
| injection completeness at H-alpha, line flux = 1 continuum sample | 47.5% | >= 50%: fail |
| completeness at 0.3 / 3 continuum samples | 29% / 76% | |
| H-alpha location | RP sample 16, found identically on both halves of the Be stars | |
| Be stars with variable G flagged spectrally variable | 161 / 1,546 = 10.4% | |

## Reading
- The data are right: the Be-minus-constant mean spectrum shows a clean H-alpha excess at RP sample 16 (5.5%).
- The noise is not: z > 5 should almost never fire on constant stars, but it fires on 2.6-5%. Transit-to-transit
  shape changes in constant stars are far above the quoted errors, most likely instrumental (field of view, CCD row,
  across-scan position, gate) in these partially calibrated spectra.
- Known Be stars are flagged at 6% against a 2.6% false-alarm rate: the statistic barely separates them.

## Full-search cost if a revised method passes
The pilot read 1,641 row groups (~180 GB) in about 2 runner-hours. The G<15 golden sample is ~69,000 row groups
(7.2 TB): about 85 runner-hours, roughly 5 hours on 18 runners.
