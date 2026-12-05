# SearchChev vs Gaia DR4: results (4 December 2026)

Scored against the registered tests of README.md (27 Nov) and AMENDMENT_29NOV.md. Frozen files untouched.

## Verdict

| Prediction | Result | Verdict |
|---|---|---|
| P1 (VARIABLE, 550 matched pairs) | candidates 544/550 (98.9%) vs controls 137/550 (24.9%) VARIABLE; McNemar b=409, c=2, one-sided exact p = 1.6e-119 (score_p1.py) | PASS |
| P2 (DR4 G light curve shows the ZTF period) | 549 pairs: catalogue 286 vs controls 7; McNemar b=283, c=4, p=1.1e-78 | PASS |
| P4 (selection-function partitions, DR4 vs DR3) | SCoPe-confirmed detections: 76.9% (DR3) -> 99.6% (DR4) with a variability result; every S/N bin rises, largest rise in the lowest bin (45.6 -> 99.3%) | PASS |
| P5 (new variables with a DR4 result) | 38 of 38 VARIABLE | PASS |
| P3 (trends in VARIABLE fraction) | amplitude FAIL (p=0.135); G PASS (p=0.0083); log P above 10 d FAIL (p=0.72) | 1 of 3 directions confirmed; as a whole FAIL |

## P1: matching note

159 of the 550 controls are absent from `gaiadr4.dr3_neighbourhood`. The registered 1-arcsec position fallback finds a DR4 source for all 159 (maximum separation 0.23 arcsec; `control_pos1arcsec.csv`). An earlier tally the same day counted those 159 as not VARIABLE and gave controls 18.5% (b=443, c=1); with the registered fallback the control fraction is 24.9% and the result is b=409, c=2. Every pair is now matched; `p1_pairs.csv` lists both flags per pair.

## P2: scored 5 Dec from the DR4 bulk files

The DataLink service kept failing, so p2_github.py reads the per-transit G epochs from the DR4 bulk EpochPhotometry parquet files (https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/Photometry/EpochPhotometry/) and runs dr4_lc_periods.py unchanged; the bulk files carry no rejected_by_* columns, so the script's flag filter (applied only when present) keeps every valid epoch. Result in p2_result.csv. The history below records the earlier failed attempts.

## P2: earlier attempts (4 Dec)

The flags table confirms `has_epoch_photometry = true` for the stars tested, and DR4 DataLink lists an `EPOCH_PHOTOMETRY` product for them
(`https://gea.esac.esa.int/data-server/datalink/links?ID=978017860650218112&RELEASE=Gaia+DR4`; the working ID form is `ID=Gaia+DR4+<source_id>&LINKING_PARAMETER=SOURCE_ID`).
Every request for `RETRIEVAL_TYPE=EPOCH_PHOTOMETRY` on 4 Dec 2026 failed on the server: HTTP 500 `IllegalStateException: getOutputStream() has already been called for this response`
(`esavo.sl.controller.DataRetrievalController.dumpException`), or an empty reply/timeout. Tested on 4 stars (2 candidates, 2 controls), csv/ecsv/votable, with and without the `Gaia DR4` ID prefix, repeated retries, single and 2-ID batches.
The ARI TAP mirror (gaia.ari.uni-heidelberg.de) has no DR4 epoch photometry table (only `all_source_photometry` and variability tables). The ESA TAP has no `gaiadr4` epoch photometry table either.
`EPOCH_FLAGS_VARI` and `EPOCH_PHOTOMETRY_CCD` do respond (HTTP 200). The CCD-level product is not the registered per-transit G light curve and carries none of the
rejection flags that dr4_lc_periods.py expects, so using it would change the registered analysis; it was not used. No data were downloaded for P2 and no number is reported. P2 should be run when the endpoint is repaired, with dr4_lc_periods.py unchanged.

## P3: DR4 VARIABLE fraction among the 5,778 v1 candidates

Matching: dr4_flags_raw.csv, one row per DR3 sid (probable_match first, then smallest angular_distance). 5,774 candidates have a DR4 flag (4 NOT_AVAILABLE or unmatched excluded); 5,724 are VARIABLE (99.1%).
Test: Cochran-Armitage trend (scores = bin index), one-sided in the predicted direction, alpha = 0.01 each. Wilson 95% intervals per bin are in `p3_bins.csv`; test statistics in `p3_trend_tests.csv`; code `score_p3.py`.

| Variable | Predicted | z | one-sided p | Result |
|---|---|---|---|---|
| Amplitude (5 quintile bins) | increasing | +1.10 | 0.135 | FAIL |
| G (6 bins, 13-19 mag) | decreasing with fainter | -2.40 | 0.0083 | PASS |
| log P, bins above 10 d (3 bins) | decreasing | +0.60 | 0.72 | FAIL |

Bin fractions (VARIABLE/n): amplitude 98.9, 99.3, 99.1, 98.9, 99.6%; G 13-14 100% (102/102), 14-15 98.6%, 15-16 99.7%, 16-17 99.5%, 17-18 98.9%, 18-19 98.4%; log P 0.05-0.16 d 97.0%, 0.16-0.5 98.8%, 0.5-1.6 99.3%, 1.6-5 99.4%, 5-15.8 99.5%, 15.8-50 98.7%, 50-158 99.1%, 158-500 100% (20/20).
The fractions sit near 99% in every bin, so all effects are small (a few tenths of a percent to about 2 points) and the bins have little room to differ.

## Deviations and choices not fixed in the registration

* Amplitude bin edges were not specified ("5 bins"): equal-count quintiles of the 5,774 matched candidates were used (edges 0.044, 0.084, 0.108, 0.133, 0.169, 0.998 mag).
* log P: 8 log-spaced bins over 0.05-500 d (0.5 dex). The 10 d boundary is not a bin edge, so the "above 10 d" test uses the 3 bins with lower edge >= 10 d (15.8-50, 50-158, 158-500 d); the 5-15.8 d bin is excluded from that test.
* G: 1-mag bins 12-19; the 12-13 bin is empty (candidates have G >= 13), so 6 bins are tested.
* Trend scores are bin indices 0,1,2,...; the G result (p=0.0083) is within a factor 1.2 of the alpha boundary and could cross it under a different scoring convention.
* P2: not performed (above). No other deviation from the amendment.

## Files
`p3_bins.csv`, `p3_trend_tests.csv`, `score_p3.py`, this file.


## P4 and P5

`score_p4.py` (run with SFRERUN=/home/claude/sf/sfr2) on `sf_dr4_xmatch.csv` (all 11,238 detections matched through dr3_neighbourhood by `sf_dr4_fast.py`); bins in `p4_bins.csv`, tile-bootstrap intervals as in the paper. Of the 2,709 Gaia-quiet detections (no SCoPe gate), DR4 flags 97.6% VARIABLE, 0.8% POSSIBLE, 1.6% NON_VARIABLE. P5: `new38_dr4.csv`, all 38 VARIABLE.
