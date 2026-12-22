# Frozen before any calibration data existed (22 Dec 2026)
- Detected: S above the maximum TRAIN control S (separate thresholds with/without a red companion) AND each date half gives S > 9 at the full-data field.
- Search opens only if holdout false positives <= 1 and >= 40% of usable positives (median S/N >= 4 per bin) are recovered and shuffled spectra do not trigger.
- The hump model was tuned on one star, which is excluded from the recovery count.
- Private pilot notes sha256: 60d8e9189858d76a6c2abc5ca9d7c60d790a787bd41f29a7545d4ee852fc3e8c

# Round 1 result (22 Dec 2026): FAILED, search not opened
Holdout false positives 2 of 79 (allowed 1). Known magnetic systems recovered 7 of 59.
Round 1 holdout is spent. Round 2 is judged only on lists/fresh_*.csv, extracted after round 1 was scored.
The search stars are extracted and sealed now; they stay unscored until a round 2 detector is frozen and passes on the fresh stars.
