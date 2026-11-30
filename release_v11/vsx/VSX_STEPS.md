# VSX submission steps (38 stars)

**Live VSX check, 30 November 2026** (API cone search, radius 30 arcsec = 0.00833 deg, JSON): all 38 stars returned no VSX object. No star is newly in VSX. A positive-control query on RR Lyr returned the star correctly. Per-star result is in the last column of `vsx_submission.csv`. Repeat the check on the star's position immediately before submitting each one.

Submission needs a logged-in AAVSO account at https://vsx.aavso.org. Use **Submit new variable** (Add Star), one star per form (38 forms). Nothing has been submitted.

## Field mapping (vsx_submission.csv -> VSX form)
| CSV column | VSX field |
|---|---|
| name_suggestion | Name (Gaia DR3 <source_id>) |
| ra_j2000_hms, dec_j2000_dms (or ra_deg, dec_deg) | Coordinates, J2000 |
| variability_type | Variability type: EA or EW where the paper assigns it (6 stars); VAR for the other 32 |
| period_d | Period (days); for EA/EW this is the orbital period given in the paper's table |
| epoch_hjd | Epoch (HJD): time of minimum for EA/EW (phase-binned ZTF r light curve), time of maximum for VAR |
| max_mag, min_mag, mag_band | Max/min magnitude and band "r (ZTF)": from each star's ZTF r light curve: max = 5th percentile; min = 95th percentile (VAR) or faintest phase-binned median (EA/EW); see mag_note column |
| reference | Reference / source: Ray 2026, Zenodo doi:10.5281/zenodo.24579691 |
| amplitude_r_mag | Remarks (amplitude, 5-95 per cent r range) |

## Notes
* Magnitude range: amp_r is the 5-95 per cent range of the ZTF r magnitudes, so max/min are approximate; VSX accepts "(" for uncertain values if you prefer.
* Types: the paper does not assign types to the other 32 stars (the true period may be twice the ZTF period for non-eclipsing types); VAR with the ZTF period is therefore used, and period may need the "uncertain" flag in VSX.
* Gaia G is not used for the magnitude range.
* Publish the Zenodo v1.1 first so the cited DOI shows the 38 stars.
