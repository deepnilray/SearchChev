# Supernova checks for the SearchChev channel-21 Gaia DR4 archival transients

Run 2026-12-19 13:16 UTC.  Code: archsn/sncheck.py.  UNAVAILABLE = lookup failed (never a negative result).  C1 REVIEW = a spectrum taken during the flare was saved for a human to classify; C1 INCONCLUSIVE = no spectrum during the flare.  C5 is a note only.  C6 (UV) skipped; X-ray is C14.

Verdict (three outcomes only; a check that is not PASS is never by itself evidence against a supernova): **strong photometric SN** = (C2 or C10 off-nuclear PASS) and C3 PASS and C7 PASS and no AGN/echo flag (C9 FAIL, C14 X-ray flag, C13 FAIL); **evidence against a normal SN** only when a check actively FAILs (named); otherwise **SN-consistent, insufficient data**, listing the data that would settle it.  Spectroscopic confirmation additionally needs a human to see SN features in a C1 REVIEW spectrum.

## Assumptions (C2 floor, C10-C15)

- C2: a photocentre shift below 10 mas is INCONCLUSIVE whatever its significance or error (never PASS or FAIL) (Gaia scan-angle-dependent centroiding of extended hosts); the C2 shift s is already the transient-to-quiet-photocentre offset, because the fit weights each transit by f = transient flux / total flux (photocentre shift = f s), i.e. it is the shift scaled by total/transient flux.
- C10 nucleus: nearest Pan-STARRS DR2 mean-table object within 3" with PSF-Kron > 0.05 mag (i band, else r); if none is extended the nearest object is used and C10 is INCONCLUSIVE.  Transient position = Gaia DR4 mean position (gaiadr4.gaia_source) + quiet-photocentre offset (dA, dD) + s from the C2 fit, taking the epoch AL values as residuals about the DR4 source solution (if their median |AL| exceeds 1" the code instead uses (1 - mean f) s).  Error budget per axis: Gaia ra/dec errors, the full C2 covariance of (dA+sA, dD+sD), PS1 raMeanErr/decMeanErr, a PS1 systematic floor of 0.030" and a frame tie of 0.010" (PS1 DR2 is calibrated to early Gaia releases).  Galaxies have no proper motion, so the epoch difference is ignored.  Significance is the 2-D Mahalanobis distance; PASS (off-nuclear) if > 3 sigma and > 0.1"; FAIL (nuclear) if within 3 sigma of zero, offset < 0.05" and the largest 1-sigma axis < 0.05"; otherwise INCONCLUSIVE.  The physical offset uses the Planck18 angular-diameter distance at the C4 redshift.  Gaia and PS1 centroid extended light differently, so a host-morphology term of order tens of mas is not modelled; the PS1 mean (2009-2014 epochs) predates the flares unless C11 says otherwise.
- C11: PS1 DR2 detection table of the PS1 object within 1.5"; psfQfPerfect > 0.85; host flux = median of detections outside [non-detection - 30 d, peak + 400 d] per filter (>= 3 needed), its robust scatter added to the errors; window = [non-detection - 30, peak + 100] d, these points enter the C3 fit as ps1::grizy (AB, uJy).
- C12: run only when the Gaia peak G < 18; ASAS-SN Sky Patrol v2 (pyasassn) serves light curves only for catalogued sources within 5"; quality G only; PASS = >= 2 window epochs > 5 sigma above the baseline median with < 5% baseline outliers; FAIL = >= 10% baseline outliers.
- C13: NEOWISE-R single exposures (IRSA neowiser_p1bs_psd, 3") with qual_frame > 0, qi_fact > 0, saa_sep > 0, moon_masked 00, nb <= 1, na = 0, cc_flags 0 in the band; visits split at 50 d gaps; baseline = pre-flare visits (else >= 2 visits > 4 yr after peak); echo window 0.5-3 yr after peak.  FAIL (strong long echo) = >= 2 visits > 5 sigma spanning >= 300 d and >= 0.3 mag brightening in W1 or W2; any > 3 sigma visit otherwise is INCONCLUSIVE.
- C14: eRASS1 main (J/A+A/682/A34/erass1-m; eROSITA-DE sky only, Galactic l 180-360) and ROSAT 2RXS within 15".  2RXS is J/A+A/588/A103 on VizieR (IX/52 is the XXL survey, not 2RXS).  A match is an AGN flag (INCONCLUSIVE, blocks 'strong'), not a FAIL.
- C15: 6dFGS DR3 (VII/259/spectra) and 2dFGRS (VII/250/2dfgrs) within 3.6"; q_z >= 3 redshifts go to C1/C4 as host redshifts; both surveys predate the Gaia-era flares, so they cannot classify the transient.

| object | C1 | C2 | C3 | C4 | C5 | C7 | C8 | C9 | C10 | C11 | C12 | C13 | C14 | C15 | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AT 2017kjm | INCONCLUSIVE | PASS | PASS | PASS | UNAVAILABLE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | PASS | UNAVAILABLE | INCONCLUSIVE | strong photometric SN | PASS: C2,C3,C4,C7,C9,C13 | FAIL: - |
| AT 2015gi | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | NOTE | PASS | INCONCLUSIVE | PASS | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | evidence against a normal SN: C10 FAIL (nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.039+-0.032" = 0.05+-0) | PASS: C3,C4,C7,C9,C13,C14 | FAIL: C10 |
| AT 2016jmf | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | evidence against a normal SN: C10 FAIL (nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.002+-0.032" (0.1 sigm) | PASS: C7,C9,C13,C14 | FAIL: C10 |
| AT 2016jmh | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | PASS | PASS | INCONCLUSIVE | SN-consistent, insufficient data (would settle it: C3: denser multi-band photometry around peak; C1: a spectrum taken during the flare) | PASS: C2,C7,C9,C13,C14 | FAIL: - |
| AT 2017kje | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | strong photometric SN | PASS: C3,C4,C7,C9,C10,C13,C14 | FAIL: - |
| AT 2017kjg | INCONCLUSIVE | PASS | PASS | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | SN-consistent, insufficient data (would settle it: resolve the AGN/echo flag(s) C14 X-ray (host AGN diagnostics (WISE colours, emission-line ratios); deeper X-ray coverage (eRASS1 / pointed)); C1: a spectrum taken during the flare) | PASS: C2,C3,C7,C9,C13 | FAIL: - |
| AT 2015go | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | PASS | PASS | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | SN-consistent, insufficient data (would settle it: C2/C10 off-nuclear position: Gaia flare transits over a wider scan-angle range, or a sharper host nucleus position (HST/Legacy Survey) or a 2-D C2 shift; C3: denser multi-band photometry around peak; C1: a spectrum taken during the flare) | PASS: C7,C8,C9,C13,C14 | FAIL: - |
| AT 2015gq | INCONCLUSIVE | FAIL | PASS | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | evidence against a normal SN: C2 FAIL (offset constrained below 100 mas (|s|=18+2x6 mas): nuclear) | PASS: C3,C4,C7,C9,C13,C14 | FAIL: C2 |
| AT 2016jme | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | UNAVAILABLE | PASS | INCONCLUSIVE | PASS | FAIL | INCONCLUSIVE | UNAVAILABLE | PASS | UNAVAILABLE | INCONCLUSIVE | evidence against a normal SN: C10 FAIL (nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.010+-0.032" = 0.02+-0) | PASS: C4,C7,C9,C13 | FAIL: C10 |
| AT 2015gs | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | UNAVAILABLE | PASS | INCONCLUSIVE | PASS | FAIL | INCONCLUSIVE | UNAVAILABLE | PASS | UNAVAILABLE | INCONCLUSIVE | evidence against a normal SN: C10 FAIL (nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.014+-0.032" = 0.04+-0) | PASS: C2,C4,C7,C9,C13 | FAIL: C10 |
| AT 2015ha | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | INCONCLUSIVE | evidence against a normal SN: C7 FAIL (repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 e) | PASS: C9,C13,C14 | FAIL: C7 |
| AT 2017kjl | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | UNAVAILABLE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | INCONCLUSIVE | UNAVAILABLE | PASS | UNAVAILABLE | INCONCLUSIVE | SN-consistent, insufficient data (would settle it: C3: denser multi-band photometry around peak; C1: a spectrum taken during the flare) | PASS: C2,C7,C9,C13 | FAIL: - |

## Details

### AT 2017kjm (Gaia DR4 1664434796548366848)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 883982648962213888 MJD 52339.0 (peak-5671 d) class=GALAXY z=0.03080982 sep=0.0"
- **C2 PASS**: off-nuclear photocentre shift 86 mas at PA 209 deg (38.6 sigma, permutation p=0.002)
- **C3 PASS**: CC: v19-2009ip z=0.031, Delta chi2=27.8 over SALT3
- **C4 PASS**: M_G,peak=-19.13 at z=0.0308 (spec); no K-correction; peak = brightest Gaia transit
- **C5 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 86 sigma); ATLAS baseline S/N>5 fraction 0.000 of 189 nights
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 28 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.00; no Milliquas match
- **C10 INCONCLUSIVE**: transient-nucleus offset 0.094+-0.032" = 0.06+-0.02 kpc at z=0.0308 (spec) (3.0 sigma); nucleus = PS1 objID 182092046667869806 (extended, PSF-Kron=1.72, 70 det, 0.01" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 182092046667869806: 64 good detections MJD 55288-56874; g: 0 in window, 9 baseline; i: 0 in window, 16 baseline; r: 0 in window, 14 baseline; y: 0 in window, 15 baseline; z: 0 in window, 10 baseline
- **C12 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.7 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess 1.6 sigma, brightest -0.02 mag vs pre-flare baseline
- **C14 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2015gi (Gaia DR4 1561192922443217280)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 1489633793399613440 MJD 52797.0 (peak-4523 d) class=GALAXY z=0.06730494 sep=0.1"
- **C2 INCONCLUSIVE**: shift 4.1+-1.0 mas (4.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 PASS**: CC: v19-2011ei z=0.067, Delta chi2=143.7 over SALT3
- **C4 PASS**: M_G,peak=-19.27 at z=0.0673 (spec); no K-correction; peak = brightest Gaia transit
- **C5 NOTE**: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 290 nights
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 58 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- **C10 FAIL**: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.039+-0.032" = 0.05+-0.04 kpc at z=0.0673 (spec) (1.2 sigma); nucleus = PS1 objID 172862083373022360 (extended, PSF-Kron=1.45, 74 det, 0.04" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 172862083373022360: 69 good detections MJD 55216-56864; g: 0 in window, 9 baseline; i: 0 in window, 22 baseline; r: 0 in window, 10 baseline; y: 0 in window, 16 baseline; z: 0 in window, 12 baseline
- **C12 INCONCLUSIVE**: not run: Gaia peak G=18.25 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.2 sigma, brightest -0.10 mag vs pre-flare baseline; W2: max excess 2.1 sigma, brightest -0.22 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=104); 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2016jmf (Gaia DR4 3481034060985986304)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 INCONCLUSIVE**: shift 8.2+-3.3 mas (5.5 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=-0.4 (SALT3 x1=-2.16 c=-0.23); best nugent-sn1bc
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 50 sigma); ATLAS baseline S/N>5 fraction 0.000 of 187 nights
- **C8 INCONCLUSIVE**: 3 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.12; no Milliquas match
- **C10 FAIL**: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.002+-0.032" (0.1 sigma); nucleus = PS1 objID 73451764976757156 (extended, PSF-Kron=0.87, 58 det, 0.01" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 73451764976757156: 53 good detections MJD 55268-56828; g: 0 in window, 8 baseline; i: 0 in window, 21 baseline; r: 0 in window, 7 baseline; y: 0 in window, 10 baseline; z: 0 in window, 7 baseline
- **C12 INCONCLUSIVE**: not run: Gaia peak G=18.71 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.9 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 0.5 sigma, brightest -0.05 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2016jmh (Gaia DR4 6421299780555354240)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 69 mas at PA 137 deg (125.7 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 28.6, v19-2011ht)
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 115 sigma)
- **C8 INCONCLUSIVE**: 12 BP/RP epochs with S/N>3 spanning 15 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.05; no Milliquas match
- **C10 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- **C11 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30)
- **C12 UNAVAILABLE**: ASAS-SN Sky Patrol: ValueError: one or more of the listed cols is not a column name in the selected catalog
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.14 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2017kje (Gaia DR4 3801800394951159424)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra 6dFGS 52912 MJD 53141.4 (peak-4753 d) class=GALAXY z=0.04647 sep=2.9"; 2dFGRS TGN230Z234 MJD 51251.0 (peak-6643 d) class=GALAXY z=0.04670000076293945 sep=2.8"
- **C2 INCONCLUSIVE**: shift 7.5+-2.6 mas (2.9 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 PASS**: CC: v19-2013ge z=0.046, Delta chi2=39.4 over SALT3
- **C4 PASS**: M_G,peak=-17.50 at z=0.0463 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 156 nights
- **C8 INCONCLUSIVE**: 1 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- **C10 PASS**: off-nuclear: transient-nucleus offset 1.295+-0.042" = 1.22+-0.04 kpc at z=0.0463 (spec) (30.9 sigma); nucleus = PS1 objID 105121652450364088 (extended, PSF-Kron=1.03, 1 det, 1.30" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 105121652454834108: 3 good detections MJD 56029-56272; g: 0 in window, 2 baseline (too few to subtract); z: 0 in window, 1 baseline (too few to subtract)
- **C12 INCONCLUSIVE**: not run: Gaia peak G=19.24 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess 0.5 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.04 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: host spectra only, taken years before the flare (redshift passed to C1/C4): 6dFGS 52912 z=0.04647 GALAXY sep=2.9" (6dFGS 2001-2009); 2dFGRS TGN230Z234 z=0.04670000076293945 GALAXY sep=2.8" (2dFGRS 1997-2002)

### AT 2017kjg (Gaia DR4 4729808343602281856)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 32 mas at PA 241 deg (11.2 sigma, permutation p=0.002)
- **C3 PASS**: CC: v19-2011ht z=0.400, Delta chi2=130.1 over SALT3
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 32 sigma)
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 66 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- **C10 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- **C11 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30)
- **C12 INCONCLUSIVE**: not run: Gaia peak G=19.08 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.2 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline
- **C14 INCONCLUSIVE**: AGN flag: X-ray source within 15" (eRASS1 source at 2.8" (MLFlux1=2.64390614e-13)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2015go (Gaia DR4 4706866071415670528)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 INCONCLUSIVE**: shift 3.0+-0.9 mas (3.7 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 26.7, nugent-sn2n)
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- **C8 PASS**: reddens by 1.66 mag over 37 d (5.8 sigma)
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.10; no Milliquas match
- **C10 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- **C11 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30)
- **C12 INCONCLUSIVE**: not run: Gaia peak G=18.38 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.2 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.05 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2015gq (Gaia DR4 4971353559117822848)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra 2dFGRS TGS460Z308 MJD 52172.0 (peak-5073 d) class=GALAXY z=0.11909999698400497 sep=0.6"
- **C2 FAIL**: offset constrained below 100 mas (|s|=18+2x6 mas): nuclear
- **C3 PASS**: CC: nugent-sn2p z=0.119, Delta chi2=43.0 over SALT3
- **C4 PASS**: M_G,peak=-18.79 at z=0.1191 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 30 sigma); ATLAS baseline S/N>5 fraction 0.000 of 237 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.28; no Milliquas match
- **C10 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- **C11 INCONCLUSIVE**: outside the Pan-STARRS 3pi footprint (dec < -30)
- **C12 INCONCLUSIVE**: not run: Gaia peak G=20.06 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.6 sigma, brightest +0.03 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.19 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: host spectra only, taken years before the flare (redshift passed to C1/C4): 2dFGRS TGS460Z308 z=0.11909999698400497 GALAXY sep=0.6" (2dFGRS 1997-2002)

### AT 2016jme (Gaia DR4 1319888289519895808)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 1565009169562494976 MJD 53142.0 (peak-4349 d) class=GALAXY z=0.1072114 sep=0.1"
- **C2 INCONCLUSIVE**: shift 1.0+-3.9 mas (0.3 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 146.7, v19-2009n)
- **C4 PASS**: M_G,peak=-17.85 at z=0.1072 (spec); no K-correction; peak = brightest Gaia transit
- **C5 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma); ATLAS baseline S/N>5 fraction 0.000 of 246 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- **C10 FAIL**: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.010+-0.032" = 0.02+-0.06 kpc at z=0.1072 (spec) (0.3 sigma); nucleus = PS1 objID 142482388556383595 (extended, PSF-Kron=0.89, 66 det, 0.01" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 142482388556383595: 61 good detections MJD 55257-56848; g: 0 in window, 7 baseline; i: 0 in window, 21 baseline; r: 0 in window, 11 baseline; y: 0 in window, 11 baseline; z: 0 in window, 11 baseline
- **C12 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.9 sigma, brightest -0.07 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.12 mag vs pre-flare baseline
- **C14 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2015gs (Gaia DR4 856097590387755776)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 14 mas at PA 38 deg (11.1 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=2.6 (SALT3 x1=4.58 c=-0.50); best salt3
- **C4 PASS**: M_G,peak=-20.01 at z=0.1359 (spec); no K-correction; peak = brightest Gaia transit
- **C5 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 16 sigma); ATLAS baseline S/N>5 fraction 0.000 of 264 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- **C10 FAIL**: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.014+-0.032" = 0.04+-0.08 kpc at z=0.1359 (spec) (0.4 sigma); nucleus = PS1 objID 175581657393031237 (extended, PSF-Kron=0.54, 89 det, 0.00" from the Gaia position)
- **C11 INCONCLUSIVE**: 6 PS1 epochs in the window, none at S/N>5 (added to C3): PS1 objID 175581657393031237: 79 good detections MJD 55254-57055; g: 0 in window, 11 baseline; i: 6 in window, 16 baseline; r: 0 in window, 11 baseline; y: 0 in window, 17 baseline; z: 0 in window, 18 baseline
- **C12 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.4 sigma, brightest +0.02 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.27 mag vs pre-flare baseline
- **C14 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2015ha (Gaia DR4 5058279608380695424)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 INCONCLUSIVE**: shift 7.6+-0.8 mas (13.7 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=-5.2 (SALT3 x1=5.00 c=0.52); best v19-2013ej
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 FAIL**: repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 episodes (flare peak 83 sigma); ATLAS baseline S/N>5 fraction 0.000 of 247 nights
- **C8 INCONCLUSIVE**: slope 0.44+-0.28 mag/100 d over 112 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.21; no Milliquas match
- **C10 INCONCLUSIVE**: no Pan-STARRS DR2 object within 3" (no nucleus position)
- **C11 INCONCLUSIVE**: no Pan-STARRS DR2 object within 3"
- **C12 INCONCLUSIVE**: not run: Gaia peak G=18.01 is not < 18 (ASAS-SN depth)
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.0 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.12 mag vs pre-flare baseline
- **C14 PASS**: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

### AT 2017kjl (Gaia DR4 1213211407946130176)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 89 mas at PA 7 deg (21.8 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=3.1 (SALT3 x1=-0.37 c=-0.04); best salt3
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 162 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- **C10 INCONCLUSIVE**: transient-nucleus offset 0.094+-0.032" (2.9 sigma); nucleus = PS1 objID 132032279238707930 (extended, PSF-Kron=0.88, 68 det, 0.01" from the Gaia position)
- **C11 INCONCLUSIVE**: no PS1 epochs in the flare window: PS1 objID 132032279238707930: 63 good detections MJD 55256-56882; g: 0 in window, 8 baseline; i: 0 in window, 21 baseline; r: 0 in window, 12 baseline; y: 0 in window, 11 baseline; z: 0 in window, 11 baseline
- **C12 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C13 PASS**: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.05 mag vs pre-flare baseline
- **C14 UNAVAILABLE**: skipped: per-object time budget (540 s) used up
- **C15 INCONCLUSIVE**: no 6dFGS/2dFGRS spectrum within 3.6"

