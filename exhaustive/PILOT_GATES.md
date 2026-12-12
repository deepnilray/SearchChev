# Pilot gates for channels 7 and 8 (fixed 12 Dec 2026, before any pilot data)

Pilot sky: 2 dev tiles (thresholds) and 2 sealed tiles (gate), chosen with seed 20261212 from channel 1's search tiles
with 1e5-4e5 ZTF rows and dec >= -25 (`common.pilot_tiles`). Thresholds are hashed into `thresholds.json` before any
sealed tile is read. Matched constants: DR4 NON_VARIABLE, RUWE < 1.4, isolated (no Gaia star within 3 arcsec, G 13-18.5);
they include unrecognised variables, so every false-alarm rate is an upper bound.

## Channel 7 (box least squares)
PASS only if all hold on the sealed tiles:
1. false-alarm rate on matched constants (prefilter rate x BLS pass rate) <= 0.002;
2. injected box eclipses with depth >= 0.1 mag and period <= 30 d recovered at the period (or half/double) >= 50%;
3. added value: >= 10% of recovered injections are missed by both channel-1 shortcuts (`ls_pass`, `ecl_pass`);
4. DR4 VARIABLE stars of an ECL class recovered >= 30%.

## Channel 8 (aperiodic statistics)
PASS only if all hold on the sealed tiles:
1. false-alarm rate on matched constants <= 0.002 (threshold set at 0.001 on dev constants);
2. recovery >= 50% in each cell: dips >= 0.3 mag lasting >= 3 d (FWHM); outbursts >= 0.5 mag; linear trends >= 0.3 mag
   over the baseline; damped random walks with sigma >= 0.15 mag;
3. DR4 VARIABLE stars whose class is exactly one of ECL, RR, CEP, T2CEP, LPV, YSO, CV, RS (as realsky.ZTF_VISIBLE) recovered >= 50%.
Hits with a Lomb-Scargle log FAP <= -10 are reported as periodic and handed to the periodic channels.

A STOP is reported with its reasons; nothing is rerun with changed thresholds without a logged deviation.
No pilot hit is called new; pilot hits go through the full vetting and prior-art chain with the full run.
