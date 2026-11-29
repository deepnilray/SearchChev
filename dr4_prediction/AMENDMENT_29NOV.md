# Amendment to the SearchChev Gaia DR4 prediction (29 November 2026, before DR4 on 2 December 2026)

This amendment fixes, before DR4 exists, every analysis choice the original prediction (27 Nov, README.md) left open.
The frozen files (prediction_candidates.csv, control_list.csv, score_dr4.py, README.md; hashes in SHA256SUMS) are unchanged.

## P1 (DR4 VARIABLE fraction, candidates vs controls)
* Controls were obtained for 550 of the 1,156 sampled candidates (README). Which pairs succeeded depended on server
  availability, but the succeeded pairs differ from the lost ones: their candidates are fainter (median G 17.12 vs 16.79,
  Mann-Whitney p < 0.001), of slightly larger amplitude (0.128 vs 0.119 mag, p = 0.004) and at slightly lower dec (p = 0.02);
  period and RA do not differ (p = 0.81, 0.18).
* Primary P1 test therefore uses the 550 matched pairs only: McNemar test on (candidate VARIABLE, control VARIABLE),
  one-sided, prediction candidate > control, alpha = 0.001. The unpaired fraction over all candidates is reported as secondary.

## P2 (DR4 G light curves show the ZTF period)
* Implementation frozen in dr4_lc_periods.py (this commit): grid, normalisation, FAP method and epoch filtering as written there.
* Test: on the matched pairs with >= 20 DR4 epochs for both stars, McNemar test on (candidate FAP < 1e-3, control FAP < 1e-3
  at the paired candidate's period), one-sided, alpha = 0.001.

## P3 (DR4 VARIABLE fraction vs period, amplitude and G among candidates)
* Bins as in README. Test: Cochran-Armitage trend test per variable, alpha = 0.01 each, with predicted signs:
  amplitude increasing; G decreasing (fainter -> lower); log P decreasing over the bins above 10 d.

## Additional, risky predictions
* P4: for the 280 selection-function partitions, the fraction of ZTF-detected periodic variables with a DR4 variability
  result rises above the DR3 value of 77% in every S/N bin of Table 1 of the paper, and rises most in the lowest S/N bin.
* P5: of the new variables (new_variables_v1.csv and freeze/newstars_batch2_29nov.csv, verdict NEW), more than half have
  a DR4 variability result (VARIABLE or POSSIBLE).

Every outcome will be reported whatever it is.
