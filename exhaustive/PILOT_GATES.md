# Pilot gates for channels 7 and 8 (fixed 12 Dec 2026, before any pilot data) and 1b (fixed 13 Dec 2026, before any 1b data)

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

## Channel 1b (channel 1's frozen detector on DR4-processed, unflagged stars; fixed 13 Dec 2026)
Targets: stars with a DR4 vari_summary row, phot_variable_flag not VARIABLE, RUWE < 1.4, isolated, G 13-18.5
(`realsky.target_mask(g, "ch1b")`; disjoint from channel 1's targets, and together they cover every DR4-unflagged star).
Nothing is re-tuned: channel 1's frozen classifier and threshold, cheap cut, shortcuts, lunar rule and temporal-consistency
check (`realsky.ch1_decide`). Pilot sky: 4 tiles from the same pool as above, seed 20261213, excluding the 4 tiles of the
channel 7/8 pilot (`ch01b.tiles_1b`). Up to 3000 cheap-cut survivors featurized per tile.
PASS only if all hold:
1. false-alarm rate on matched constants (cheap-cut rate x detector pass rate) <= 0.005, measured on >= 2000 processed
   constants. These constants are the very stars 1b searches, so the rate is an upper bound that includes real variables;
2. sinusoids injected into matched constants with semi-amplitude >= 0.05 mag and period 0.05-20 d recovered at the period
   (or half/double, 1%) >= 50%;
3. DR4 VARIABLE stars of the ZTF-visible classes (realsky.ZTF_VISIBLE) recovered >= 50% (channel 1: 63% sealed recall),
   measured on >= 100 processed known stars.
In 2, the cell must hold >= 200 injections with >= 100 processed cheap-cut survivors. A cheap-cut rejection counts as a
miss in 2 and 3; stars cut off by the time budget are not counted as misses (rate = cheap-cut pass fraction x recovered
fraction among the processed survivors).

A STOP is reported with its reasons; nothing is rerun with changed thresholds without a logged deviation.
No pilot hit is called new; pilot hits go through the full vetting and prior-art chain with the full run.

## Re-pilot notes, 13 Dec 2026 (gates unchanged)
- Channel 1b, pilot version 2: the first pilot (run 49074617984) measured no false-alarm rate, because it looked for the
  matched constants inside the 1b target set, which holds none. Version 2 measures them on each tile directly; a
  constant rejected by the cheap cut counts as evaluated (a decided non-hit), as injections already did, and the
  minimum of 2000 applies to evaluated constants; in addition the detector must have run on at least 100 surviving
  constants (added before the version-2 data; it can only make the gate stricter). Known-star losses are logged by step (diagnostic only). Fresh tiles.
- Channel 8, detector version 3: events must be seen on >= 2 consecutive observed nights; each score component is judged
  against its own dev-constant tail. Diagnostic only: the share of injected events that fall on >= 2 observed nights,
  and recovery among those. Fresh tiles.

## Deviations

- 12 Dec 2026, deviations 1 and 2 (EXHAUSTIVE.md log): lunar rule. Hard windows 1.0351 d, 0.9673 d, 29.53 d (+-0.5%) are
  aliases; their halves, thirds, doubles and triples are flagged LUNAR_HARMONIC and rejected only if they fail the
  preregistered lunar-phase test (squared residuals over errors vs lunar illumination: Spearman >= 0.3, p < 0.01, >= 30 points). Channel 7 applies it to the box-search period,
  channel 8 to stars that pass the score and are strongly periodic. Pilot run 48995512941 ran on the code before both
  deviations; its gate is recomputed with this rule before thresholds are frozen.
- 13 Dec 2026, version-2 detectors for channels 7 and 8 after their first pilots stopped (DECISIONS.md). Gates above are
  unchanged. Re-pilots use fresh tiles: 4 dev and 2 sealed, seed 20261214, none used by any earlier pilot
  (`pilot.tiles_v2`). Channel 7: per-duration grid, red-noise-scaled S/N (`snr_red`), single-night share <= 0.5,
  threshold from all 4 dev parts at a 0.0005 target; STOP if fewer than 2000 dev BLS runs (`dev_sample`). Channel 8:
  event statistics `dip_ev` and `burst_ev` added to the score.
