# Channel 1b: frozen rules (committed before the full search)

**Version 1, 13 Dec 2026.** Fixed before any 1b search result exists. Any later change needs a dated
`deviation_code_sha:` line with its reason, logged in DECISIONS.md.

frozen_code_sha: 47cd7733aec5d09c
(sha256 of frozen.joblib + realsky.py + lunar_alias.py + varwise_gaia_hunt.py + vet_pending.py + dossier.py +
ci_shard.sh + .github/workflows/realsky-1b.yml, concatenated in that order, first 16 hex.)
frozen_fingerprint (classifier, from the pilot): 1f6a59fcaae23814a4fc91b978cce8da9af2a63e51c998a583d4cc8145525cfb

## What is searched
Every DR4 star with a vari_summary row and phot_variable_flag not VARIABLE, RUWE < 1.4, G 13-18.5, in channel 1's
search tiles (dec >= -25, all latitudes in the manifest, extra orders included): `realsky.py --targets ch1b`, the exact
complement of channel 1's targets. Results: branch realsky-1b-results, sealed after every tile.

## Detector
Channel 1's frozen detector, unchanged: cheap cut 1.392 (iqr/err), classifier score >= 0.9567, periodogram or eclipse
shape test, lunar rule (deviation 2), early/late temporal consistency. Vetting and dossiers as channel 1.

## Gate (pilot run 49081210460 and comparison run 49080755136): PASS
- False alarms on matched constants: 0 of 6461 processed (19987 evaluated); 95% upper bound about 0.05% (gate 0.5%).
- Injections, semi-amplitude >= 0.05 mag, period 0.05-20 d: 85% of 545 (gate 50%).
- Known variables: periodic classes (ECL, RR, RS, CEP, T2CEP) match channel 1 in matched bins of amplitude, period, G
  and epochs, D = +0.024, 95% CI -0.145 to 0.143 (restated gate, post-hoc class split, DECISIONS.md 13 Dec).

## Detection limits (pilot injections, sinusoids)
- Semi-amplitude: 15% recovered at 0.01-0.03 mag, 58% at 0.03-0.05, 82% at 0.05-0.1, 87% at 0.1-0.3.
- Period: 44% at 0.05-0.3 d, 63% at 0.3-1 d, 66% at 1-5 d, 66% at 5-20 d, 53% at 20-50 d.
- Known classes: YSOs 2-3% and LPVs 6-9% recovered in both 1 and 1b; the periodic detector does not find aperiodic or
  long-period variability (channel 8 covers YSO and accretion variability).
- Not searched: stars with a neighbour within 3 arcsec (channel 2), G > 18.5, dec < -25, RUWE >= 1.4.
