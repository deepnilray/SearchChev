# Frozen before any calibration data existed (22 Dec 2026)
- Detected: S above the maximum TRAIN control S (separate thresholds with/without a red companion) AND each date half gives S > 9 at the full-data field.
- Search opens only if holdout false positives <= 1 and >= 40% of usable positives (median S/N >= 4 per bin) are recovered and shuffled spectra do not trigger.
- The hump model was tuned on one star, which is excluded from the recovery count.
- Private pilot notes sha256: 60d8e9189858d76a6c2abc5ca9d7c60d790a787bd41f29a7545d4ee852fc3e8c

# Round 1 result (22 Dec 2026): FAILED, search not opened
Holdout false positives 2 of 79 (allowed 1). Known magnetic systems recovered 7 of 59.
Round 1 holdout is spent. Round 2 is judged only on lists/fresh_*.csv, extracted after round 1 was scored.
The search stars are extracted and sealed now; they stay unscored until a round 2 detector is frozen and passes on the fresh stars.

# Round 2 rule, frozen 2026-12-22T14:24:58Z, before any fresh spectrum was opened
- Built only on round 1 stars. detect2.py sha256 23ad8b52d313f37656aeca9b76a3afc4a7d70b40471d518947b5c0500c0c91e3; rule2.py sha256 96dd9331dec4dbe18b95f6eb75ac292a829e64c2ac44586d4d331dd7df258019
- Detected: median S/N >= 3 per bin AND (flicker: V > 2.2 with both date halves > 1.5, OR humps: S > 50 with both halves supporting the field).
- PASS: at most 2 false positives among fresh_wd + fresh_wdm, and >= 40% of usable (S/N >= 4) fresh_pos recovered. Scored once.
- Flicker alone marks a variable infrared source. It is not by itself proof of a magnetic field.

# Round 2 result (22 Dec 2026): PASSED
Fresh ordinary stars: 0 of 131 flagged. Fresh known magnetic systems: 12 of 19 usable recovered (13 of 27 overall).
Search opened afterwards and scored privately.

# Wide survey (started 22 Dec 2026)
5405 Gentile Fusillo+2021 sources (Plx > 3 mas, |b| > 10): all with Pwd < 0.9 to G 17.8, then G < 17.0. Same frozen detector and rule. Results sealed.
