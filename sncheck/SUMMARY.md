# Supernova checks for the SearchChev channel-21 Gaia DR4 archival transients

Run 2026-12-19 10:37 UTC.  Code: archsn/sncheck.py.  UNAVAILABLE = lookup failed (never a negative result).  C1 REVIEW = a spectrum taken during the flare was saved for a human to classify; C1 INCONCLUSIVE = no spectrum during the flare.  C5 is a note only.  C6 (X-ray/UV) skipped by design.

Overall rules: 'spectroscopically confirmed' only after a human finds SN features in a C1 REVIEW spectrum; 'strong photometric SN' if C2 PASS and C3 PASS and C4 not FAIL.

| object | C1 spectra | C2 astrometry | C3 LC fit | C4 M_peak | C5 radio | C7 quiescence | C8 colour | C9 host AGN | overall |
|---|---|---|---|---|---|---|---|---|---|
| AT 2017kjm | INCONCLUSIVE | PASS | PASS | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | strong photometric SN | PASS: C2,C3,C4,C7,C9 | FAIL: - |
| AT 2015gi | INCONCLUSIVE | PASS | PASS | PASS | NOTE | PASS | INCONCLUSIVE | PASS | strong photometric SN | PASS: C2,C3,C4,C7,C9 | FAIL: - |
| AT 2016jmf | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C2,C7,C9 | FAIL: - |
| AT 2016jmh | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C2,C7,C9 | FAIL: - |
| AT 2017kje | INCONCLUSIVE | FAIL | PASS | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C3,C4,C7,C9 | FAIL: C2 |
| AT 2017kjg | INCONCLUSIVE | PASS | PASS | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | strong photometric SN | PASS: C2,C3,C7,C9 | FAIL: - |
| AT 2015go | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | PASS | PASS | not confirmed | PASS: C2,C7,C8,C9 | FAIL: - |
| AT 2015gq | INCONCLUSIVE | FAIL | PASS | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C3,C4,C7,C9 | FAIL: C2 |
| AT 2016jme | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C4,C7,C9 | FAIL: C2 |
| AT 2015gs | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C2,C4,C7,C9 | FAIL: - |
| AT 2015ha | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | not confirmed | PASS: C2,C9 | FAIL: C7 | AGN/variability caution |
| AT 2017kjl | INCONCLUSIVE | PASS | INCONCLUSIVE | UNAVAILABLE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | not confirmed | PASS: C2,C7,C9 | FAIL: - |

## Details

### AT 2017kjm (Gaia DR4 1664434796548366848)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 883982648962213888 MJD 52339.0 (peak-5671 d) class=GALAXY z=0.03080982 sep=0.0"
- **C2 PASS**: off-nuclear photocentre shift 86 mas at PA 209 deg (38.6 sigma, permutation p=0.002)
- **C3 PASS**: CC: v19-2009ip z=0.031, Delta chi2=27.8 over SALT3
- **C4 PASS**: M_G,peak=-19.13 at z=0.0308 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 86 sigma); ATLAS baseline S/N>5 fraction 0.000 of 189 nights
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 28 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.00; no Milliquas match

### AT 2015gi (Gaia DR4 1561192922443217280)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 1489633793399613440 MJD 52797.0 (peak-4523 d) class=GALAXY z=0.06730494 sep=0.1"
- **C2 PASS**: off-nuclear photocentre shift 4 mas at PA 337 deg (4.6 sigma, permutation p=0.00599)
- **C3 PASS**: CC: v19-2011ei z=0.067, Delta chi2=143.7 over SALT3
- **C4 PASS**: M_G,peak=-19.27 at z=0.0673 (spec); no K-correction; peak = brightest Gaia transit
- **C5 NOTE**: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 290 nights
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 58 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match

### AT 2016jmf (Gaia DR4 3481034060985986304)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 8 mas at PA 73 deg (5.5 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=-0.4 (SALT3 x1=-2.16 c=-0.23); best nugent-sn1bc
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 50 sigma); ATLAS baseline S/N>5 fraction 0.000 of 187 nights
- **C8 INCONCLUSIVE**: 3 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.12; no Milliquas match

### AT 2016jmh (Gaia DR4 6421299780555354240)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 69 mas at PA 137 deg (125.7 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 28.6, v19-2011ht)
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 115 sigma)
- **C8 INCONCLUSIVE**: 12 BP/RP epochs with S/N>3 spanning 15 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.05; no Milliquas match

### AT 2017kje (Gaia DR4 3801800394951159424)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 FAIL**: offset constrained below 100 mas (|s|=7+2x3 mas): nuclear
- **C3 PASS**: CC: v19-2013ge z=0.046, Delta chi2=39.4 over SALT3
- **C4 PASS**: M_G,peak=-17.50 at z=0.0463 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 156 nights
- **C8 INCONCLUSIVE**: 1 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match

### AT 2017kjg (Gaia DR4 4729808343602281856)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 32 mas at PA 241 deg (11.2 sigma, permutation p=0.002)
- **C3 PASS**: CC: v19-2011ht z=0.400, Delta chi2=130.1 over SALT3
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 32 sigma)
- **C8 INCONCLUSIVE**: 2 BP/RP epochs with S/N>3 spanning 66 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match

### AT 2015go (Gaia DR4 4706866071415670528)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 3 mas at PA 25 deg (3.7 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 26.7, nugent-sn2n)
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- **C8 PASS**: reddens by 1.66 mag over 37 d (5.8 sigma)
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.10; no Milliquas match

### AT 2015gq (Gaia DR4 4971353559117822848)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 FAIL**: offset constrained below 100 mas (|s|=18+2x6 mas): nuclear
- **C3 PASS**: CC: nugent-sn2p z=0.119, Delta chi2=43.0 over SALT3
- **C4 PASS**: M_G,peak=-18.79 at z=0.1191 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 30 sigma); ATLAS baseline S/N>5 fraction 0.000 of 237 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.28; no Milliquas match

### AT 2016jme (Gaia DR4 1319888289519895808)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN): other spectra SDSS 1565009169562494976 MJD 53142.0 (peak-4349 d) class=GALAXY z=0.1072114 sep=0.1"
- **C2 FAIL**: offset constrained below 100 mas (|s|=1+2x4 mas): nuclear
- **C3 INCONCLUSIVE**: no SN template fits (best reduced chi2 146.7, v19-2009n)
- **C4 PASS**: M_G,peak=-17.85 at z=0.1072 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma); ATLAS baseline S/N>5 fraction 0.000 of 246 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match

### AT 2015gs (Gaia DR4 856097590387755776)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 14 mas at PA 38 deg (11.1 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=2.4 (SALT3 x1=4.58 c=-0.50); best salt3
- **C4 PASS**: M_G,peak=-20.01 at z=0.1359 (spec); no K-correction; peak = brightest Gaia transit
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 16 sigma); ATLAS baseline S/N>5 fraction 0.000 of 264 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match

### AT 2015ha (Gaia DR4 5058279608380695424)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 8 mas at PA 178 deg (13.7 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=-5.2 (SALT3 x1=5.00 c=0.52); best v19-2013ej
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 FAIL**: repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 episodes (flare peak 83 sigma); ATLAS baseline S/N>5 fraction 0.000 of 247 nights
- **C8 INCONCLUSIVE**: slope 0.44+-0.28 mag/100 d over 112 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.21; no Milliquas match

### AT 2017kjl (Gaia DR4 1213211407946130176)
- **C1 INCONCLUSIVE**: no spectrum during the flare (not evidence against a SN)
- **C2 PASS**: off-nuclear photocentre shift 89 mas at PA 7 deg (21.8 sigma, permutation p=0.002)
- **C3 INCONCLUSIVE**: Ia vs CC Delta chi2=2.3 (SALT3 x1=-0.41 c=-0.04); best salt3
- **C4 UNAVAILABLE**: no host redshift; VizieR UNAVAILABLE (VizieR sweep: RemoteServiceError: ERROR: service adql_query is not available yetERROR : service adql_query is not availa)
- **C5 INCONCLUSIVE**: no radio source within 5": VLASS1=0, FIRST=0, NVSS=0
- **C7 PASS**: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 162 nights
- **C8 INCONCLUSIVE**: 0 BP/RP epochs with S/N>3 spanning 0 d
- **C9 PASS**: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match

