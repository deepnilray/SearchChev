# SearchChev catalogue v1.1: method and numbers

Deepnil Ray (ORCID 0000-0001-8779-0700). Search frozen 27 November 2026, 03:45 UTC; vetting and prior-art checks complete 29 November 2026. Version 1.1 supersedes the counts of version 1 (v1: 5,778 stars, 32 new; v1.1: 6,843 stars, 38 new). The full description is in the accompanying paper (paper sections 2-5, file `searchchev_v2.pdf` in the preprint).

## 1. Targets and light curves
* Gaia DR3 sources with 13 <= G <= 18.5, RUWE < 1.4, no entry in `vari_summary` and `phot_variable_flag` not VARIABLE, at |b| >= 15 deg and Dec >= -25 deg, in the HEALPix partitions of the ZTF HATS archive (orders 4, 5, 6).
* 2,796 partitions (136 order-4, 2,646 order-5, 14 order-6; 10,700 deg2) contain 40,386,274 such stars; 13,893,129 have an isolated, matched ZTF r-band light curve with at least 60 epochs that passes a pre-filter and were scored.
* ZTF DR23 PSF light curves from the IRSA HATS archive; each Gaia star is matched to the ZTF object with most epochs within 1.5 arcsec; stars with another target star within 3 arcsec are dropped. The detector runs on the r-band light curve; vetting uses every g, r and i light curve, kept separate.

## 2. Detector
* Shape features (Lomb-Scargle period 0.1-200 d, power and false-alarm probability, 5-95 per cent amplitude, amplitude over median error, reduced chi2, skewness, von Neumann ratio) plus a box-fit eclipse channel; a gradient-boosted classifier maps them to a score.
* A star is a search hit if the score exceeds the frozen threshold, a channel passes, and each half of the light curve recovers the period independently. A separate short-period channel (20 min to 2.4 h) is used for the catalogue but not in the selection function.
* Sealed validation: tiles were assigned to training, validation or search by a seeded manifest before any light curve was downloaded; classifier and threshold were frozen before the validation tiles were opened once (AUC 0.954, shuffled-label control 0.494).

## 3. Vetting (grade A/B only are catalogued)
1. The period is recovered (within 1 per cent, factors 0.5, 1, 2) with log10 FAP < -3 in at least two separate ZTF light curves (different fields, CCD quadrants or filters); no Gaia star brighter than G+1 between 1 and 8 arcsec.
2. Where at least two seasons can be tested, the period is detected in at least half and at least two of them.
3. Neither the period nor twice it lies within 1 per cent of a sampling alias.
4. For P > 1 d, phases are evenly covered.
5. No brighter Gaia star within 6 arcsec, none two magnitudes brighter within 12 arcsec.
Failing any rule, or sharing the period with other stars in the same tile, gives grade C, which is never claimed. Grade A: amplitude >= 0.08 mag with at least three agreeing light curves in both g and r, or amplitude >= 0.15 mag with two; otherwise B.

## 4. Prior art (rules registered 24 November 2026)
A catalogue star is known if it appears in VSX within 5 arcsec (or within 30 arcsec with the same period), in any of 17 VizieR variable-star catalogues, in SIMBAD with a variable type, in ALeRCE with a periodic class at probability >= 0.8, or in the latest SCoPe release (Healy et al. 2024) with variable probability >= 0.8 and either class probability >= 0.8 or a matching period. Column `known_in_catalogue` is true for these (5,989 stars).

Two refinements were made after registration and apply to every star:
* **Arevalo variable-class rule.** A match to the ZTF machine-learning catalogue of Arevalo et al. (2026) counts as known only when its class is a variable-star class, because that catalogue also classifies sources as non-variable (`code/arevalo_classify.py`).
* **Vetting of all three partition orders.** Vetting reads light curves from all three partition orders (4, 5 and 6) (`code/vet.py`, `code/vet_o46.py`).
The v1.1 catalogue (6,843 stars) contains the 5,778 v1 stars and 1,065 further stars (column `batch` = v2).

## 5. New variables
Catalogue stars in no catalogue (103) were inspected on Pan-STARRS1 gri images (galaxies and blends within 3 arcsec dropped), checked for a known variable within 30 arcsec and for ZTF magnitude more than 0.5 mag brighter than G with no BP-RP (uncertain), and every light curve was inspected by eye. 38 are claimed as new: none is listed as variable in VSX, any VizieR catalogue, SIMBAD, ALeRCE, SNAD or ZVAR; ZVAR periodograms recover the period of 27 of them. The ZTF period may be half the true period for non-eclipsing types; in `new_variables_v2.csv` the period equals the value in the paper's table (for eclipsing and contact binaries, the orbital period).

## 6. Selection function
In random partitions the frozen detector is run on Gaia-flagged and Gaia-quiet stars; C = N_flagged / (N_flagged + N_quiet) is the fraction of ZTF-detectable periodic variables for which DR3 published a variability result. The headline (SCoPe-confirmed variables on both sides) is 77 per cent (75-78 per cent). Files in `selection_function/`.

## 7. Files
* `catalogue_v2.csv`: 6,843 grade A/B stars. Columns: source_id, ra, dec, G, bp_rp, period_d (refined period if available, else search period), amp_r_mag (5-95 per cent r-band range), grade, channel, n_agree (agreeing light curves), seasons_tested, seasons_detected, scope_status, known_in_catalogue, new_variable, batch (v1 or v2), period_paper_d (paper-table period, filled only for the 38 new variables; differs from period_d where the paper lists the orbital period of a binary).
* `new_variables_v2.csv`: the 38 new variables (32 from v1 plus 6 from batch v2) with type (EA, EW or `--` not assigned) and whether the ZVAR periodogram recovers the period.
* `selection_function/`: binned results and the denominator tile list.
* `code/`: scripts for the numbers, figures, vetting, prior-art checks and selection function.
* The Gaia DR4 prediction and v1 files remain in version 1 of this record; the repository is https://github.com/deepnilray/SearchChev.
