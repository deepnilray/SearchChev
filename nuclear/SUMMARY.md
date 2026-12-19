# Nuclear-transient (TDE / AGN flare) classification of the channel-21 Gaia DR4 archival transients

Run 2026-12-19 16:57 UTC.  Rules pre-registered in archsn/NUCLEAR_PLAN.md; code archsn/nuclearcheck.py (reuses sncheck.py C1-C15).  UNAVAILABLE = lookup failed, never a negative result.  No object is called 'not a TDE' for lack of data.  Labels are photometric; a classification needs a spectrum.

Criteria: a = hot, nearly constant colour (Gaia BP-RP of the transient and/or epoch XP blackbody); b = peak M_G -18 to -22; c = TDE model beats SN templates with a slow decline; d = single event, quiet non-stochastic baseline; e = no host AGN indicator.

| label | n |
|---|---|
| strong TDE candidate | 0 |
| AGN flare | 2 |
| ambiguous nuclear transient | 9 |
| nuclear, SN-consistent | 5 |
| off-nuclear (see sncheck) | 32 |
| insufficient data | 3 |

| object | label | nuclear | a | b | c | d | e | BP-RP / T_col | colour slope (mag/100 d) | XP dchi2 SN-hot / T_bb | M_G | dchi2 SN-TDE / tau_rest | C2 shift (mas) | C10 offset (") | AGN indicators |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AT 2015gv | AGN flare | YES | INCONCLUSIVE | PASS | INCONCLUSIVE | FAIL | FAIL | 0.15 / 12981 | 0.26+-0.27 | -1.0 / 20000 | -21.68 | -0.1 / 20 | 2.9+-1.2 | 0.028+-0.032 | Milliquas (A) stochastic baseline (SF ratio 3.45) |
| AT 2016jmd | AGN flare | YES | INCONCLUSIVE | PASS | FAIL | FAIL | FAIL | - / - | -+-- | - / - | -20.70 | -23.8 / 10 | 2.1+-3.6 | 0.015+-0.032 | Milliquas (N) stochastic baseline (SF ratio 2.12) |
| AT 2015gi | ambiguous nuclear transient | YES | INCONCLUSIVE | PASS | INCONCLUSIVE | FAIL | PASS | 0.63 / 7241 | 0.46+-0.84 | 0.1 / 8000 | -19.23 | 9.3 / 61 | 4.1+-1.0 | 0.039+-0.032 | stochastic baseline (SF ratio 3.16) |
| AT 2015gq | ambiguous nuclear transient | YES | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -5.6 / 6000 | -18.79 | 6.5 / 56 | 17.9+-6.2 | -+-- | - |
| AT 2015gu | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 25000 | - | 0.4 / 60 | 5.3+-6.6 | -+-- | - |
| AT 2015gx | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.11 / 12122 | -+-- | -0.0 / 12500 | - | -4.0 / 47 | 8.7+-1.5 | -+-- | - |
| AT 2015gy | ambiguous nuclear transient | YES | INCONCLUSIVE | PASS | PASS | FAIL | PASS | 0.65 / 8078 | -+-- | -0.1 / 8000 | -20.42 | 10.1 / 49 | 2.2+-1.1 | 0.027+-0.032 | stochastic baseline (SF ratio 2.42) |
| AT 2016jlz | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | FAIL | 0.89 / 6271 | -0.73+-0.54 | -12.7 / 6000 | - | -5.9 / 62 | 4.8+-2.5 | -+-- | AllWISE W1-W2=0.97 |
| AT 2016jme | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 3.3 / 40000 | -17.73 | 0.0 / 80 | 1.0+-3.9 | 0.010+-0.032 | - |
| AT 2017kjf | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -22.4 / 10000 | - | -0.1 / 26 | 1.6+-7.9 | 0.001+-0.032 | - |
| AT 2017kji | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -9.3 / 8000 | - | 3.9 / 24 | 4.7+-5.7 | 0.037+-0.032 | - |
| AT 2015go | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | -0.33 / 26410 | 4.48+-0.77 | 0.4 / 20000 | - | 2.3 / 10 | 3.0+-0.9 | -+-- | stochastic baseline (SF ratio 1.60) |
| AT 2015gr | nuclear, SN-consistent | YES | FAIL | FAIL | INCONCLUSIVE | PASS | PASS | 0.97 / 5520 | -6.52+-6.63 | -2.3 / 6000 | -15.28 | 0.2 / 160 | 3.1+-1.4 | 0.027+-0.032 | - |
| AT 2015ha | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 0.15 / 11584 | 0.44+-0.28 | -43.0 / 8000 | - | 3.9 / 56 | 7.6+-0.8 | -+-- | C7 repeated activity |
| AT 2016jmc | nuclear, SN-consistent | YES | INCONCLUSIVE | PASS | FAIL | FAIL | PASS | - / - | -+-- | -1.3 / 40000 | -18.03 | 4.7 / 18 | 1.5+-4.5 | -+-- | stochastic baseline (SF ratio 2.07) |
| AT 2016jmf | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.20 / 10873 | -125.91+-164.23 | -41.0 / 15000 | - | 1.2 / 10 | 8.2+-3.3 | 0.002+-0.032 | - |
| AT 2014ig | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | -0.11 / 16587 | -+-- | 0.0 / 15000 | - | 3.5 / 19 | 13.1+-5.0 | -+-- | - |
| AT 2014ih | off-nuclear (see sncheck) | OFF | FAIL | PASS | FAIL | PASS | PASS | 1.88 / 3839 | -+-- | -13.5 / 6000 | -18.79 | -2.1 / 10 | 241.8+-6.4 | 0.241+-0.032 | - |
| AT 2014ii | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 2.1 / 40000 | -19.23 | -3.3 / 72 | 62.6+-4.3 | 0.078+-0.032 | - |
| AT 2014ij | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 25000 | -18.58 | 0.2 / 53 | 67.1+-10.3 | 0.068+-0.032 | - |
| AT 2014ik | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -0.0 / 10000 | - | 1.0 / 32 | 103.1+-9.9 | -+-- | - |
| AT 2015gj | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -7.4 / 12500 | -20.76 | 0.5 / 72 | 9.5+-2.4 | 0.254+-0.032 | - |
| AT 2015gn | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | FAIL | INCONCLUSIVE | PASS | 0.30 / 10207 | -27.00+-779.68 | -10.4 / 10000 | -19.44 | 0.3 / 22 | 66.5+-15.0 | 0.071+-0.034 | - |
| AT 2015gp | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.1 / 30000 | -18.88 | -1.0 / 10 | 323.5+-5.3 | 0.326+-0.032 | - |
| AT 2015gs | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.7 / 8000 | -20.01 | -0.4 / 10 | 13.6+-5.0 | 0.014+-0.032 | - |
| AT 2015gt | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 15000 | - | -0.2 / 34 | 11.1+-4.2 | -+-- | - |
| AT 2015gz | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.74 / 6942 | 14.78+-282.09 | -103.9 / 10000 | - | -11.1 / 10 | 277.5+-8.6 | 0.276+-0.033 | - |
| AT 2015hb | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.2 / 8000 | - | 0.5 / 20 | 64.7+-10.5 | 0.055+-0.032 | - |
| AT 2016jlw | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.44 / 8702 | 239.28+-715.01 | -0.8 / 8000 | - | -0.0 / 59 | 53.3+-2.1 | -+-- | - |
| AT 2016jlx | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | PASS | PASS | 0.66 / 7306 | -7.66+-7.51 | -37.0 / 15000 | - | -2.0 / 14 | 98.3+-3.8 | -+-- | - |
| AT 2016jly | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -5.3 / 10000 | - | -0.4 / 89 | 12.2+-2.1 | -+-- | - |
| AT 2016jma | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | PASS | - / - | -+-- | -0.2 / 10000 | - | -1.4 / 10 | 559.7+-7.7 | 0.586+-0.032 | C7 repeated activity |
| AT 2016jmg | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | - / - | -+-- | -200.2 / 6000 | - | -0.2 / 13 | 13.5+-1.4 | -+-- | stochastic baseline (SF ratio 4.23) |
| AT 2016jmh | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.27 / 10151 | -1.01+-2.77 | -101.2 / 15000 | - | 1.6 / 18 | 68.7+-0.8 | -+-- | - |
| AT 2016jmi | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | 0.1 / 10000 | - | -0.9 / 45 | 28.6+-1.8 | 0.047+-0.032 | - |
| AT 2017kjc | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | PASS | FAIL | PASS | 0.42 / 8822 | -+-- | -0.2 / 15000 | - | 30.1 / 36 | 12.6+-0.9 | -+-- | stochastic baseline (SF ratio 2.92) |
| AT 2017kjd | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 3.12 / 3000 | -+-- | -0.6 / 10000 | - | -1.3 / 62 | 75.5+-4.6 | -+-- | stochastic baseline (SF ratio 2.30) |
| AT 2017kje | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 1.01 / 5552 | -+-- | -0.3 / 6000 | -17.39 | -2.5 / 34 | 7.5+-2.6 | 1.295+-0.042 | stochastic baseline (SF ratio 1.68) |
| AT 2017kjg | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.66 / 7314 | 0.30+-0.66 | -25.3 / 6000 | - | 6.3 / 59 | 31.9+-3.3 | -+-- | - |
| AT 2017kjh | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.49 / 8324 | -+-- | -0.0 / 6000 | - | 1.6 / 21 | 10.6+-2.7 | 0.062+-0.032 | - |
| AT 2017kjj | off-nuclear (see sncheck) | OFF | FAIL | PASS | FAIL | INCONCLUSIVE | PASS | 0.04 / 12435 | 3.30+-0.58 | -434.2 / 8000 | -19.19 | -20.1 / 24 | 20.8+-3.3 | -+-- | - |
| AT 2017kjk | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.38 / 9201 | -+-- | -131.7 / 15000 | - | -0.0 / 10 | 371.4+-86.7 | 0.322+-0.092 | - |
| AT 2017kjl | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | PASS | - / - | -+-- | -0.8 / 12500 | - | -29.1 / 17 | 88.8+-5.6 | 0.094+-0.032 | stochastic baseline (SF ratio 2.94) |
| AT 2017kjm | off-nuclear (see sncheck) | OFF | FAIL | PASS | FAIL | PASS | PASS | 0.45 / 8108 | 5.73+-0.68 | -73.0 / 10000 | -19.13 | -0.9 / 19 | 85.6+-2.6 | 0.094+-0.032 | - |
| AT 2017kjn | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.00 / 13873 | -78.57+-495.48 | -3.5 / 6000 | - | -2.2 / 15 | 309.4+-5.7 | 0.302+-0.032 | - |
| AT 2017kjo | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.0 / 8000 | - | -0.3 / 243 | 10.6+-3.1 | 0.034+-0.032 | - |
| AT 2018mww | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | PASS | 0.73 / 6914 | -+-- | -0.1 / 10000 | -18.77 | -0.6 / 51 | 20.5+-5.3 | 0.110+-0.032 | - |
| AT 2019abbc | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | PASS | PASS | - / - | -+-- | -69.9 / 6000 | - | -12.4 / 27 | 29.3+-4.2 | -+-- | - |
| AT 2015gw | insufficient data | YES | FAIL | FAIL | FAIL | INCONCLUSIVE | PASS | 0.52 / 7697 | -+-- | 41.0 / 6000 | -16.84 | -0.1 / 10 | 13.3+-60.8 | 0.040+-0.036 | - |
| AT 2015hc | insufficient data | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | PASS | - / - | -+-- | 1.9 / 10000 | - | -7.9 / 10 | 2370.4+-1766.5 | -+-- | stochastic baseline (SF ratio 1.79) |
| AT 2016jmb | insufficient data | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | PASS | - / - | -+-- | -8.2 / 40000 | - | -1.7 / 10 | 3078.0+-199.2 | -+-- | stochastic baseline (SF ratio 2.08) |

## Details

### AT 2015gv: AGN flare
- nuclear=YES; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=FAIL e=FAIL; AGN host indicators: Milliquas (A); variability: stochastic baseline (SF ratio 3.45); extras: weak NEOWISE mid-IR excess
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 2.9+-1.2 mas, scan span 90 deg, 2-D=True; C10 offset 0.028" (0.9 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.15+-0.19 (dereddened 0.02) -> T_bb=12981 K at z=0.238 (spec); slope +0.26+-0.27 mag/100 d over 162 d, 4 epochs
- **N2b INCONCLUSIVE**: XP S/N=7.5; Delta chi2(best SN - hot)=-1.0; blackbody best T=20000 K
- **N3 PASS**: M_G,peak=-21.68 (spec-z 0.2376, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.1 (tde-exp, tau_rest=20 d, T=17535 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=185+-31 d (z=0.238), chi2 exp 204.1 / pl 331.0 (10 dof), 11 post-peak points over 323 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.1 (tde-exp, tau_rest=20 d, T=17535 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=185+-31 d (z=0.238), chi2 exp 204.1 / pl 331.0 (10 dof), 11 post-peak points over 323 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 3.45 (stochastic, AGN-like): Gaia G raw SF ratio 4.35 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 3.45 (72/939 pairs)
- C2 INCONCLUSIVE: shift 2.9+-1.2 mas (2.4 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=0.7 (SALT3 x1=-3.81 c=-0.50); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- C9 FAIL: AGN indicator(s): Milliquas match (type A)
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.028+-0.032" = 0.11+-0.12 kpc at z=0.2376 (spec) (0.9 sigma); nucleus = PS1 objID 138531573954152475 (extended, PSF-Kron=0.89, 67 det, 0.03" from the Gaia position)
- C13 INCONCLUSIVE: weak or short mid-IR excess (SNe IIn can also show this): 5 visits 0.5-3 yr after peak; W1: max excess 15.5 sigma, brightest -0.64 mag vs pre-flare baseline; W2: max excess 8.2 sigma, brightest -0.69 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray); classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmd: AGN flare
- nuclear=YES; a=INCONCLUSIVE b=PASS c=FAIL d=FAIL e=FAIL; AGN host indicators: Milliquas (N); variability: stochastic baseline (SF ratio 2.12); extras: eRASS1 X-ray source at 6.2" (eRASS1 Dec 2019-Jun 2020 = 3.1 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 2.1+-3.6 mas, scan span 89 deg, 2-D=True; C10 offset 0.015" (0.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: xpfit: no flare transits inside the template phase window
- **N3 PASS**: M_G,peak=-20.70 (spec-z 0.3603, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-23.8 (tde-pl, tau_rest=10 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=183+-38 d (z=0.360), chi2 exp 42.3 / pl 51.4 (14 dof), 16 post-peak points over 470 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-23.8 (tde-pl, tau_rest=10 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=183+-38 d (z=0.360), chi2 exp 42.3 / pl 51.4 (14 dof), 16 post-peak points over 470 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.12 (stochastic, AGN-like): Gaia G raw SF ratio 2.72 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.12 (177/1657 pairs)
- C2 INCONCLUSIVE: shift 2.1+-3.6 mas (0.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2016x z=0.360, Delta chi2=23.2 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma)
- C9 FAIL: AGN indicator(s): Milliquas match (type N)
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.015+-0.032" = 0.08+-0.17 kpc at z=0.3603 (spec) (0.5 sigma); nucleus = PS1 objID 145301838346013710 (extended, PSF-Kron=0.51, 55 det, 0.02" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.7 sigma, brightest -0.05 mag vs pre-flare baseline; W2: max excess 1.3 sigma, brightest -0.18 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 6.2" (MLFlux1=4.52221776e-14)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray); classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gi: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 3.16); extras: radio: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, 
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 4.1+-1.0 mas, scan span 73 deg, 2-D=True; C10 offset 0.039" (1.2 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.63+-0.23 (dereddened 0.00) -> T_bb=7241 K at z=0.067 (spec); slope +0.46+-0.84 mag/100 d over 58 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=1.6; Delta chi2(best SN - hot)=0.1; blackbody best T=8000 K
- **N3 PASS**: M_G,peak=-19.23 (spec-z 0.0673, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=9.3 (tde-exp, tau_rest=61 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=72+-3 d (z=0.067), chi2 exp 145.4 / pl 115.6 (111 dof), 26 post-peak points over 268 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=9.3 (tde-exp, tau_rest=61 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=72+-3 d (z=0.067), chi2 exp 145.4 / pl 115.6 (111 dof), 26 post-peak points over 268 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 3.16 (stochastic, AGN-like): Gaia G raw SF ratio 4.47 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 3.16 (42/1646 pairs); ATLAS c SF ratio nan (7/880 pairs); ATLAS o SF ratio 0.97 (183/22738 pairs)
- C2 INCONCLUSIVE: shift 4.1+-1.0 mas (4.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2011ei z=0.067, Delta chi2=143.7 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 290 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.039+-0.032" = 0.05+-0.04 kpc at z=0.0673 (spec) (1.2 sigma); nucleus = PS1 objID 172862083373022360 (extended, PSF-Kron=1.45, 74 det, 0.04" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=104); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gq: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 17.9+-6.2 mas, scan span 88 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=2.7; Delta chi2(best SN - hot)=-5.6; blackbody best T=6000 K
- **N3 PASS**: M_G,peak=-18.79 (spec-z 0.1191, host_z.csv:spec_simbad; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=6.5 (tde-exp, tau_rest=56 d, T=49998 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=53+-3 d (z=0.119), chi2 exp 31.8 / pl 51.0 (42 dof), 18 post-peak points over 100 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=6.5 (tde-exp, tau_rest=56 d, T=49998 K); C3 PASS | N4b: e-fold tau_rest=53+-3 d (z=0.119), chi2 exp 31.8 / pl 51.0 (42 dof), 18 post-peak points over 100 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.11 (white): Gaia G raw SF ratio 1.52 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.11 (65/736 pairs); ATLAS c SF ratio nan (1/889 pairs); ATLAS o SF ratio 1.03 (92/13848 pairs)
- C2 FAIL: offset constrained below 100 mas (|s|=18+2x6 mas): nuclear
- C3 PASS: CC: nugent-sn2p z=0.119, Delta chi2=43.0 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 30 sigma); ATLAS baseline S/N>5 fraction 0.000 of 237 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.28; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.6 sigma, brightest +0.03 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.19 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gu: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: eRASS1 X-ray source at 2.0" (eRASS1 Dec 2019-Jun 2020 = 4.6 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 5.3+-6.6 mas, scan span 85 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.4; Delta chi2(best SN - hot)=0.0; blackbody best T=25000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.4 (tde-exp, tau_rest=60 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=68+-18 d (z=0.000), chi2 exp 5.0 / pl 9.4 (8 dof), 9 post-peak points over 30 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.4 (tde-exp, tau_rest=60 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=68+-18 d (z=0.000), chi2 exp 5.0 / pl 9.4 (8 dof), 9 post-peak points over 30 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.45 (white): Gaia G raw SF ratio 1.68 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.45 (59/620 pairs)
- C2 INCONCLUSIVE: shift 5.3+-6.6 mas (0.8 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-2.7 (SALT3 x1=5.00 c=1.00); best v19-2011ht
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.38; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess 0.4 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.15 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 2.0" (MLFlux1=4.13201001e-14)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gx: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: weak NEOWISE mid-IR excess
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 8.7+-1.5 mas, scan span 77 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.11+-0.30 (dereddened 0.06) -> T_bb=12122 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=-0.0; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-4.0 (tde-exp, tau_rest=47 d, T=10001 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=76+-5 d (z=0.000), chi2 exp 53.8 / pl 75.8 (27 dof), 29 post-peak points over 219 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-4.0 (tde-exp, tau_rest=47 d, T=10001 K); C3 PASS | N4b: e-fold tau_rest=76+-5 d (z=0.000), chi2 exp 53.8 / pl 75.8 (27 dof), 29 post-peak points over 219 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (16/1168 pairs)
- C2 INCONCLUSIVE: shift 8.7+-1.5 mas (7.2 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2013ej z=0.010, Delta chi2=34.3 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.29; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 INCONCLUSIVE: weak or short mid-IR excess (SNe IIn can also show this): 5 visits 0.5-3 yr after peak; W1: max excess 3.4 sigma, brightest -0.22 mag vs pre-flare baseline; W2: max excess 1.8 sigma, brightest -0.22 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gy: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=PASS c=PASS d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.42); extras: none found
- **N0 PASS**: 11 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 2.2+-1.1 mas, scan span 89 deg, 2-D=True; C10 offset 0.027" (0.8 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.65+-0.40 (dereddened 0.01) -> T_bb=8078 K at z=0.203 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.9; Delta chi2(best SN - hot)=-0.1; blackbody best T=8000 K
- **N3 PASS**: M_G,peak=-20.42 (spec-z 0.2033, LAMOST 1206707087 (GALAXY); brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=10.1 (tde-exp, tau_rest=49 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=57+-4 d (z=0.203), chi2 exp 34.0 / pl 46.1 (39 dof), 41 post-peak points over 112 d
- **c PASS**: N4a: Delta chi2(best SN - TDE)=10.1 (tde-exp, tau_rest=49 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=57+-4 d (z=0.203), chi2 exp 34.0 / pl 46.1 (39 dof), 41 post-peak points over 112 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.42 (stochastic, AGN-like): Gaia G raw SF ratio 2.39 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.42 (154/3677 pairs)
- C2 INCONCLUSIVE: shift 2.2+-1.1 mas (2.1 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2006aa z=0.203, Delta chi2=310.6 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 18 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.76; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.027+-0.032" = 0.09+-0.11 kpc at z=0.2033 (spec) (0.8 sigma); nucleus = PS1 objID 179281591971175843 (extended, PSF-Kron=0.41, 58 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.0 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=149); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlz: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=FAIL; AGN host indicators: AllWISE W1-W2=0.97; variability: none; extras: none found
- **N0 PASS**: 29 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 4.8+-2.5 mas, scan span 90 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.89+-0.31 (dereddened 0.02) -> T_bb=6271 K at z=0.100 (assumed 0.1); slope -0.73+-0.54 mag/100 d over 145 d, 6 epochs
- **N2b INCONCLUSIVE**: XP S/N=3.8; Delta chi2(best SN - hot)=-12.7; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-5.9 (tde-exp, tau_rest=62 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=106+-8 d (z=0.000), chi2 exp 159.5 / pl 264.5 (58 dof), 60 post-peak points over 242 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-5.9 (tde-exp, tau_rest=62 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=106+-8 d (z=0.000), chi2 exp 159.5 / pl 264.5 (58 dof), 60 post-peak points over 242 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.39 (white): Gaia G raw SF ratio 2.62 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.39 (833/16181 pairs)
- C2 INCONCLUSIVE: shift 4.8+-2.5 mas (3.8 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 18.5, v19-2009dd)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 19 sigma)
- C9 FAIL: AGN indicator(s): AllWISE W1-W2=0.97
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.3 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.14 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray); classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jme: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 1.0+-3.9 mas, scan span 71 deg, 2-D=True; C10 offset 0.010" (0.3 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.5; Delta chi2(best SN - hot)=3.3; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: M_G,peak=-17.73 (spec-z 0.1072, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.0 (tde-pl, tau_rest=80 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=69+-10 d (z=0.107), chi2 exp 120.5 / pl 129.8 (128 dof), 31 post-peak points over 58 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.0 (tde-pl, tau_rest=80 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=69+-10 d (z=0.107), chi2 exp 120.5 / pl 129.8 (128 dof), 31 post-peak points over 58 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.03 (white): Gaia G raw SF ratio 1.30 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.90 (42/1871 pairs); ATLAS c SF ratio nan (3/638 pairs); ATLAS o SF ratio 1.03 (156/15914 pairs)
- C2 INCONCLUSIVE: shift 1.0+-3.9 mas (0.3 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 146.7, v19-2009n)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma); ATLAS baseline S/N>5 fraction 0.000 of 246 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.010+-0.032" = 0.02+-0.06 kpc at z=0.1072 (spec) (0.3 sigma); nucleus = PS1 objID 142482388556383595 (extended, PSF-Kron=0.89, 66 det, 0.01" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=46); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjf: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 1.6+-7.9 mas, scan span 78 deg, 2-D=True; C10 offset 0.001" (0.0 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=15.2; Delta chi2(best SN - hot)=-22.4; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.1 (tde-exp, tau_rest=26 d, T=44020 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=30+-2 d (z=0.000), chi2 exp 2.6 / pl 5.4 (8 dof), 9 post-peak points over 52 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.1 (tde-exp, tau_rest=26 d, T=44020 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=30+-2 d (z=0.000), chi2 exp 2.6 / pl 5.4 (8 dof), 9 post-peak points over 52 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (7/298 pairs)
- C2 INCONCLUSIVE: shift 1.6+-7.9 mas (0.4 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=1.4 (SALT3 x1=4.80 c=-0.35); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 48 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.07; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.001+-0.032" (0.0 sigma); nucleus = PS1 objID 155880181300667864 (extended, PSF-Kron=0.55, 67 det, 0.00" from the Gaia position)
- C13 PASS: no mid-IR echo: 4 visits 0.5-3 yr after peak; W1: max excess 0.1 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 0.4 sigma, brightest -0.04 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=127); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kji: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 4.7+-5.7 mas, scan span 71 deg, 2-D=True; C10 offset 0.037" (1.2 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.0; Delta chi2(best SN - hot)=-9.3; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=24 d, T=49982 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=29+-3 d (z=0.000), chi2 exp 19.7 / pl 14.1 (30 dof), 31 post-peak points over 13 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=24 d, T=49982 K); C3 PASS | N4b: e-fold tau_rest=29+-3 d (z=0.000), chi2 exp 19.7 / pl 14.1 (30 dof), 31 post-peak points over 13 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.90 (white): Gaia G raw SF ratio 1.39 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.90 (21/1416 pairs)
- C2 INCONCLUSIVE: shift 4.7+-5.7 mas (0.9 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: nugent-sn2n z=0.400, Delta chi2=65.9 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 18 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.30; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.037+-0.032" (1.2 sigma); nucleus = PS1 objID 145122740175225577 (extended, PSF-Kron=0.83, 68 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.0 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.11 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=58); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015go: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 1.60); extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 3.0+-0.9 mas, scan span 70 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=-0.33+-0.14 (dereddened 0.02) -> T_bb=26410 K at z=0.100 (assumed 0.1); slope +4.48+-0.77 mag/100 d over 37 d, 3 epochs
- **N2b INCONCLUSIVE**: XP S/N=3.1; Delta chi2(best SN - hot)=0.4; blackbody best T=20000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=2.3 (tde-pl, tau_rest=10 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=70+-7 d (z=0.000), chi2 exp 146.4 / pl 257.9 (28 dof), 30 post-peak points over 132 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=2.3 (tde-pl, tau_rest=10 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=70+-7 d (z=0.000), chi2 exp 146.4 / pl 257.9 (28 dof), 30 post-peak points over 132 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 1.60 (stochastic, AGN-like): Gaia G raw SF ratio 2.38 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.60 (27/2005 pairs)
- C2 INCONCLUSIVE: shift 3.0+-0.9 mas (3.7 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 26.7, nugent-sn2n)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.10; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.2 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.05 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gr: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=FAIL c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 3.1+-1.4 mas, scan span 88 deg, 2-D=True; C10 offset 0.027" (0.9 sigma, sigma_major 0.032")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.97+-0.26 (dereddened 0.02) -> T_bb=5520 K at z=0.018 (spec); slope -6.52+-6.63 mag/100 d over 8 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=2.4; Delta chi2(best SN - hot)=-2.3; blackbody best T=6000 K
- **N3 FAIL**: M_G,peak=-15.28 (spec-z 0.0177, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=160 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=90+-11 d (z=0.018), chi2 exp 27.1 / pl 64.7 (48 dof), 48 post-peak points over 40 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=160 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=90+-11 d (z=0.018), chi2 exp 27.1 / pl 64.7 (48 dof), 48 post-peak points over 40 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.06 (white): Gaia G raw SF ratio 2.20 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.06 (202/2217 pairs)
- C2 INCONCLUSIVE: shift 3.1+-1.4 mas (2.4 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 10.8, nugent-sn2p)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 17 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=-0.02; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.027+-0.032" = 0.01+-0.01 kpc at z=0.0177 (spec) (0.9 sigma); nucleus = PS1 objID 159021467678526074 (extended, PSF-Kron=3.12, 82 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.1 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 0.4 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=178); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015ha: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: C7 repeated activity; extras: none found
- **N0 PASS**: 23 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 7.6+-0.8 mas, scan span 86 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.15+-0.12 (dereddened 0.02) -> T_bb=11584 K at z=0.100 (assumed 0.1); slope +0.44+-0.28 mag/100 d over 112 d, 3 epochs
- **N2b FAIL**: SN template preferred: XP S/N=7.8; Delta chi2(best SN - hot)=-43.0; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=56 d, T=12342 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=66+-1 d (z=0.000), chi2 exp 157.8 / pl 324.7 (86 dof), 53 post-peak points over 377 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=56 d, T=12342 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=66+-1 d (z=0.000), chi2 exp 157.8 / pl 324.7 (86 dof), 53 post-peak points over 377 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.15 (white): Gaia G raw SF ratio 1.76 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.15 (106/4538 pairs); ATLAS c SF ratio nan (5/1087 pairs); ATLAS o SF ratio 1.01 (111/14531 pairs)
- C2 INCONCLUSIVE: shift 7.6+-0.8 mas (13.7 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-5.2 (SALT3 x1=5.00 c=0.52); best v19-2013ej
- C4 UNAVAILABLE: timed out after 180 s
- C7 FAIL: repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 episodes (flare peak 83 sigma); ATLAS baseline S/N>5 fraction 0.000 of 247 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.21; no Milliquas match
- C10 INCONCLUSIVE: no Pan-STARRS DR2 object within 3" (no nucleus position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.0 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.12 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmc: nuclear, SN-consistent
- nuclear=YES; a=INCONCLUSIVE b=PASS c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.07); extras: none found
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 1.5+-4.5 mas, scan span 76 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.2; Delta chi2(best SN - hot)=-1.3; blackbody best T=40000 K
- **N3 PASS**: M_G,peak=-18.03 (spec-z 0.1020, host_z.csv:spec_simbad; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=4.7 (tde-exp, tau_rest=18 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=17+-5 d (z=0.102), chi2 exp 15.8 / pl 18.3 (12 dof), 13 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=4.7 (tde-exp, tau_rest=18 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=17+-5 d (z=0.102), chi2 exp 15.8 / pl 18.3 (12 dof), 13 post-peak points over 0 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.07 (stochastic, AGN-like): Gaia G raw SF ratio 2.08 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.07 (112/2342 pairs)
- C2 INCONCLUSIVE: shift 1.5+-4.5 mas (0.8 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2006aj z=0.102, Delta chi2=74.2 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 12 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.31; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.3 sigma, brightest +0.02 mag vs pre-flare baseline; W2: max excess 0.2 sigma, brightest -0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmf: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 8.2+-3.3 mas, scan span 65 deg, 2-D=True; C10 offset 0.002" (0.1 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.20+-0.17 (dereddened 0.09) -> T_bb=10873 K at z=0.100 (assumed 0.1); slope -125.91+-164.23 mag/100 d over 0 d, 3 epochs
- **N2b FAIL**: SN template preferred: XP S/N=25.1; Delta chi2(best SN - hot)=-41.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=1.2 (tde-pl, tau_rest=10 d, T=11116 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=46+-2 d (z=0.000), chi2 exp 114.5 / pl 159.3 (92 dof), 17 post-peak points over 77 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=1.2 (tde-pl, tau_rest=10 d, T=11116 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=46+-2 d (z=0.000), chi2 exp 114.5 / pl 159.3 (92 dof), 17 post-peak points over 77 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.27 (white): Gaia G raw SF ratio 1.93 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.06 (58/1243 pairs); ATLAS c SF ratio nan (4/505 pairs); ATLAS o SF ratio 1.27 (66/8820 pairs)
- C2 INCONCLUSIVE: shift 8.2+-3.3 mas (5.5 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.4 (SALT3 x1=-2.16 c=-0.23); best nugent-sn1bc
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 50 sigma); ATLAS baseline S/N>5 fraction 0.000 of 187 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.12; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.002+-0.032" (0.1 sigma); nucleus = PS1 objID 73451764976757156 (extended, PSF-Kron=0.87, 58 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.9 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 0.5 sigma, brightest -0.05 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ig: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 13.1+-5.0 mas, scan span 67 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=-0.11+-0.30 (dereddened 0.02) -> T_bb=16587 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.1; Delta chi2(best SN - hot)=0.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=3.5 (tde-pl, tau_rest=19 d, T=12892 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=29+-1 d (z=0.000), chi2 exp 21.5 / pl 21.7 (28 dof), 28 post-peak points over 90 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=3.5 (tde-pl, tau_rest=19 d, T=12892 K); C3 PASS | N4b: e-fold tau_rest=29+-1 d (z=0.000), chi2 exp 21.5 / pl 21.7 (28 dof), 28 post-peak points over 90 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.86 (white): Gaia G raw SF ratio 1.22 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.86 (53/2214 pairs)
- C2 PASS: off-nuclear photocentre shift 13 mas at PA 333 deg (17.1 sigma, permutation p=0.002)
- C3 PASS: CC: v19-1998bw z=0.010, Delta chi2=18.8 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 87 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.18; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.0 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.10 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ih: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=PASS c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 241.8+-6.4 mas, scan span 89 deg, 2-D=True; C10 offset 0.241" (7.5 sigma, sigma_major 0.032")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=1.88+-0.34 (dereddened 0.03) -> T_bb=3839 K at z=0.117 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=3.8; Delta chi2(best SN - hot)=-13.5; blackbody best T=6000 K
- **N3 PASS**: M_G,peak=-18.79 (spec-z 0.1166, host_z.csv:spec_simbad; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.1 (tde-exp, tau_rest=10 d, T=10001 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=9+-4 d (z=0.117), chi2 exp 136.1 / pl 136.6 (72 dof), 73 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.1 (tde-exp, tau_rest=10 d, T=10001 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=9+-4 d (z=0.117), chi2 exp 136.1 / pl 136.6 (72 dof), 73 post-peak points over 0 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.77 (white): Gaia G raw SF ratio 1.04 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.77 (35/797 pairs)
- C2 PASS: off-nuclear photocentre shift 242 mas at PA 254 deg (52.5 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=3.5 (SALT3 x1=-5.00 c=1.00); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 22 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.16; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.241+-0.032" = 0.53+-0.07 kpc at z=0.1166 (spec) (7.5 sigma); nucleus = PS1 objID 160571912873025968 (extended, PSF-Kron=0.73, 122 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.8 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 0.7 sigma, brightest -0.07 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=127); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ii: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: weak NEOWISE mid-IR excess
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 62.6+-4.3 mas, scan span 79 deg, 2-D=True; C10 offset 0.078" (2.4 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=13.1; Delta chi2(best SN - hot)=2.1; blackbody best T=40000 K
- **N3 PASS**: M_G,peak=-19.23 (spec-z 0.1222, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-3.3 (tde-pl, tau_rest=72 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=114+-17 d (z=0.122), chi2 exp 38.4 / pl 24.8 (15 dof), 16 post-peak points over 375 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-3.3 (tde-pl, tau_rest=72 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=114+-17 d (z=0.122), chi2 exp 38.4 / pl 24.8 (15 dof), 16 post-peak points over 375 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.42 (white): Gaia G raw SF ratio 1.95 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.42 (112/1792 pairs)
- C2 PASS: off-nuclear photocentre shift 63 mas at PA 56 deg (15.2 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-5.3 (SALT3 x1=5.00 c=1.00); best v19-2007y
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 18 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.40; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.078+-0.032" = 0.18+-0.07 kpc at z=0.1222 (spec) (2.4 sigma); nucleus = PS1 objID 138843406208140695 (extended, PSF-Kron=0.76, 78 det, 0.02" from the Gaia position)
- C13 INCONCLUSIVE: weak or short mid-IR excess (SNe IIn can also show this): 5 visits 0.5-3 yr after peak; W1: max excess 4.1 sigma, brightest -0.14 mag vs pre-flare baseline; W2: max excess 3.7 sigma, brightest -0.25 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=90); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ij: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 67.1+-10.3 mas, scan span 81 deg, 2-D=True; C10 offset 0.068" (2.1 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.5; Delta chi2(best SN - hot)=0.0; blackbody best T=25000 K
- **N3 PASS**: M_G,peak=-18.58 (spec-z 0.1304, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.2 (tde-pl, tau_rest=53 d, T=15119 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=40+-6 d (z=0.130), chi2 exp 10.0 / pl 13.4 (15 dof), 16 post-peak points over 35 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.2 (tde-pl, tau_rest=53 d, T=15119 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=40+-6 d (z=0.130), chi2 exp 10.0 / pl 13.4 (15 dof), 16 post-peak points over 35 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.85 (white): Gaia G raw SF ratio 1.10 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.85 (58/635 pairs)
- C2 PASS: off-nuclear photocentre shift 67 mas at PA 336 deg (18.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.2 (SALT3 x1=5.00 c=-0.10); best nugent-sn2n
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 19 sigma)
- C9 PASS: no AGN indicator: no AllWISE source; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.068+-0.032" = 0.16+-0.08 kpc at z=0.1304 (spec) (2.1 sigma); nucleus = PS1 objID 107103542991276252 (extended, PSF-Kron=0.42, 64 det, 0.01" from the Gaia position)
- C13 INCONCLUSIVE: 4 NEOWISE-R visits: 0 pre-flare, 0 in 0.5-3 yr after peak, 2 late: no usable baseline/echo window
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=86); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ik: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 103.1+-9.9 mas, scan span 88 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.6; Delta chi2(best SN - hot)=-0.0; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=1.0 (tde-exp, tau_rest=32 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=72+-9 d (z=0.000), chi2 exp 22.8 / pl 48.3 (29 dof), 29 post-peak points over 50 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=1.0 (tde-exp, tau_rest=32 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=72+-9 d (z=0.000), chi2 exp 22.8 / pl 48.3 (29 dof), 29 post-peak points over 50 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (17/965 pairs)
- C2 PASS: off-nuclear photocentre shift 103 mas at PA 99 deg (27.3 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-1.6 (SALT3 x1=2.93 c=0.74); best v19-2011fu
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 14 sigma)
- C9 PASS: no AGN indicator: no AllWISE source; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 INCONCLUSIVE: no usable W1/W2 photometry
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gj: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares); radio: persistent radio source (host star formation or AGN): VLASS1=1, FIRST=1, NVSS=0
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 9.5+-2.4 mas, scan span 81 deg, 2-D=True; C10 offset 0.254" (8.0 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=17.0; Delta chi2(best SN - hot)=-7.4; blackbody best T=12500 K
- **N3 PASS**: M_G,peak=-20.76 (spec-z 0.1896, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.5 (tde-pl, tau_rest=72 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=81+-12 d (z=0.190), chi2 exp 51.0 / pl 17.3 (16 dof), 18 post-peak points over 525 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.5 (tde-pl, tau_rest=72 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=81+-12 d (z=0.190), chi2 exp 51.0 / pl 17.3 (16 dof), 18 post-peak points over 525 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.16 (white): Gaia G raw SF ratio 1.81 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.16 (34/733 pairs)
- C2 INCONCLUSIVE: shift 9.5+-2.4 mas (5.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 10.7, v19-2006aa)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 24 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.63; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.254+-0.032" = 0.83+-0.10 kpc at z=0.1896 (spec) (8.0 sigma); nucleus = PS1 objID 127942412894972649 (extended, PSF-Kron=1.29, 78 det, 0.24" from the Gaia position)
- C13 FAIL: strong long mid-IR echo in W1,W2 (favours a nuclear flare / dusty AGN or TDE): 4 visits 0.5-3 yr after peak; W1: max excess 21.6 sigma, brightest -0.39 mag vs pre-flare baseline; W2: max excess 19.8 sigma, brightest -0.52 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=30); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gn: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 66.5+-15.0 mas, scan span 85 deg, 2-D=True; C10 offset 0.071" (2.1 sigma, sigma_major 0.035")
- **N2a INCONCLUSIVE**: BP-RP=0.30+-0.29 (dereddened 0.07) -> T_bb=10207 K at z=0.135 (spec); slope -27.00+-779.68 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=12.1; Delta chi2(best SN - hot)=-10.4; blackbody best T=10000 K
- **N3 PASS**: M_G,peak=-19.44 (spec-z 0.1355, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.3 (tde-exp, tau_rest=22 d, T=49998 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=21+-1 d (z=0.135), chi2 exp 16.2 / pl 15.8 (28 dof), 29 post-peak points over 50 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=0.3 (tde-exp, tau_rest=22 d, T=49998 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=21+-1 d (z=0.135), chi2 exp 16.2 / pl 15.8 (28 dof), 29 post-peak points over 50 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (9/170 pairs)
- C2 PASS: off-nuclear photocentre shift 67 mas at PA 311 deg (6.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 24.8, v19-2009ip)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 33 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.15; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.071+-0.034" = 0.18+-0.08 kpc at z=0.1355 (spec) (2.1 sigma); nucleus = PS1 objID 107873252931314681 (extended, PSF-Kron=0.49, 82 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.01 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.21 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=55); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gp: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 323.5+-5.3 mas, scan span 61 deg, 2-D=True; C10 offset 0.326" (10.3 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.3; Delta chi2(best SN - hot)=-0.1; blackbody best T=30000 K
- **N3 PASS**: M_G,peak=-18.88 (spec-z 0.1065, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.0 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=25+-4 d (z=0.107), chi2 exp 61.0 / pl 82.1 (16 dof), 17 post-peak points over 33 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-1.0 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=25+-4 d (z=0.107), chi2 exp 61.0 / pl 82.1 (16 dof), 17 post-peak points over 33 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.25 (white): Gaia G raw SF ratio 1.51 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.25 (24/719 pairs)
- C2 PASS: off-nuclear photocentre shift 323 mas at PA 301 deg (115.5 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 475.3, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 23 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.08; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.326+-0.032" = 0.66+-0.06 kpc at z=0.1065 (spec) (10.3 sigma); nucleus = PS1 objID 142142628394420244 (extended, PSF-Kron=0.86, 85 det, 0.02" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.0 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 0.1 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=52); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gs: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 13.6+-5.0 mas, scan span 88 deg, 2-D=True; C10 offset 0.014" (0.4 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.1; Delta chi2(best SN - hot)=-0.7; blackbody best T=8000 K
- **N3 PASS**: M_G,peak=-20.01 (spec-z 0.1359, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.4 (tde-pl, tau_rest=10 d, T=49999 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=24+-6 d (z=0.136), chi2 exp 144.3 / pl 147.8 (123 dof), 54 post-peak points over 584 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.4 (tde-pl, tau_rest=10 d, T=49999 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=24+-6 d (z=0.136), chi2 exp 144.3 / pl 147.8 (123 dof), 54 post-peak points over 584 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.30 (white): Gaia G raw SF ratio 4.69 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.30 (158/2686 pairs); ATLAS c SF ratio nan (8/796 pairs); ATLAS o SF ratio 1.02 (132/19107 pairs)
- C2 PASS: off-nuclear photocentre shift 14 mas at PA 38 deg (11.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=2.6 (SALT3 x1=4.58 c=-0.50); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 16 sigma); ATLAS baseline S/N>5 fraction 0.000 of 264 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.014+-0.032" = 0.04+-0.08 kpc at z=0.1359 (spec) (0.4 sigma); nucleus = PS1 objID 175581657393031237 (extended, PSF-Kron=0.54, 89 det, 0.00" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.4 sigma, brightest +0.02 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.27 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=149); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gt: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 11.1+-4.2 mas, scan span 67 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=0.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=34 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=99+-30 d (z=0.000), chi2 exp 256.9 / pl 210.5 (19 dof), 21 post-peak points over 244 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=34 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=99+-30 d (z=0.000), chi2 exp 256.9 / pl 210.5 (19 dof), 21 post-peak points over 244 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.08 (white): Gaia G raw SF ratio 1.37 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.08 (74/1746 pairs)
- C2 PASS: off-nuclear photocentre shift 11 mas at PA 185 deg (4.3 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 1432.9, v19-1987a)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 28 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.37; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.6 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.03 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gz: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 277.5+-8.6 mas, scan span 85 deg, 2-D=True; C10 offset 0.276" (8.5 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: BP-RP=0.74+-0.25 (dereddened 0.00) -> T_bb=6942 K at z=0.100 (assumed 0.1); slope +14.78+-282.09 mag/100 d over 0 d, 2 epochs
- **N2b FAIL**: SN template preferred: XP S/N=14.4; Delta chi2(best SN - hot)=-103.9; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-11.1 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=29+-3 d (z=0.000), chi2 exp 56.0 / pl 88.9 (20 dof), 21 post-peak points over 30 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-11.1 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=29+-3 d (z=0.000), chi2 exp 56.0 / pl 88.9 (20 dof), 21 post-peak points over 30 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (7/291 pairs)
- C2 PASS: off-nuclear photocentre shift 278 mas at PA 33 deg (35.3 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=8.9 (SALT3 x1=2.09 c=1.00); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.276+-0.033" (8.5 sigma); nucleus = PS1 objID 159020129661583260 (extended, PSF-Kron=0.66, 61 det, 0.00" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=123); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015hb: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 64.7+-10.5 mas, scan span 88 deg, 2-D=True; C10 offset 0.055" (1.7 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=-0.2; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=0.5 (tde-pl, tau_rest=20 d, T=49999 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=30+-6 d (z=0.000), chi2 exp 29.0 / pl 37.2 (36 dof), 36 post-peak points over 23 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.5 (tde-pl, tau_rest=20 d, T=49999 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=30+-6 d (z=0.000), chi2 exp 29.0 / pl 37.2 (36 dof), 36 post-peak points over 23 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.98 (white): Gaia G raw SF ratio 1.33 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.98 (52/1198 pairs)
- C2 PASS: off-nuclear photocentre shift 65 mas at PA 139 deg (13.2 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=0.2 (SALT3 x1=5.00 c=-0.50); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 13 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.34; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.055+-0.032" (1.7 sigma); nucleus = PS1 objID 181931441784593463 (extended, PSF-Kron=0.40, 54 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.8 sigma, brightest -0.06 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.19 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=152); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlw: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 53.3+-2.1 mas, scan span 81 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.44+-0.26 (dereddened 0.16) -> T_bb=8702 K at z=0.100 (assumed 0.1); slope +239.28+-715.01 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=1.9; Delta chi2(best SN - hot)=-0.8; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.0 (tde-exp, tau_rest=59 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=99+-17 d (z=0.000), chi2 exp 44.4 / pl 46.7 (14 dof), 15 post-peak points over 38 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.0 (tde-exp, tau_rest=59 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=99+-17 d (z=0.000), chi2 exp 44.4 / pl 46.7 (14 dof), 15 post-peak points over 38 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.34 (white): Gaia G raw SF ratio 5.11 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.34 (146/2222 pairs)
- C2 PASS: off-nuclear photocentre shift 53 mas at PA 197 deg (32.2 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.1 (SALT3 x1=5.00 c=0.34); best v19-2012au
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 20 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.17; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess 1.3 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.11 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlx: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 98.3+-3.8 mas, scan span 78 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.66+-0.24 (dereddened 0.00) -> T_bb=7306 K at z=0.100 (assumed 0.1); slope -7.66+-7.51 mag/100 d over 7 d, 6 epochs
- **N2b FAIL**: SN template preferred: XP S/N=22.7; Delta chi2(best SN - hot)=-37.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.0 (tde-pl, tau_rest=14 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=15+-1 d (z=0.000), chi2 exp 72.3 / pl 54.1 (57 dof), 57 post-peak points over 50 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.0 (tde-pl, tau_rest=14 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=15+-1 d (z=0.000), chi2 exp 72.3 / pl 54.1 (57 dof), 57 post-peak points over 50 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.75 (white): Gaia G raw SF ratio 0.90 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.75 (71/1708 pairs)
- C2 PASS: off-nuclear photocentre shift 98 mas at PA 101 deg (75.6 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=4.8 (SALT3 x1=-4.92 c=-0.36); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 62 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.15; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jly: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 12.2+-2.1 mas, scan span 84 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=7.5; Delta chi2(best SN - hot)=-5.3; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.4 (tde-exp, tau_rest=89 d, T=10011 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=64+-9 d (z=0.000), chi2 exp 17.2 / pl 37.0 (18 dof), 17 post-peak points over 20 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.4 (tde-exp, tau_rest=89 d, T=10011 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=64+-9 d (z=0.000), chi2 exp 17.2 / pl 37.0 (18 dof), 17 post-peak points over 20 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.20 (white): Gaia G raw SF ratio 2.69 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.20 (31/1705 pairs)
- C2 PASS: off-nuclear photocentre shift 12 mas at PA 348 deg (5.7 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.1 (SALT3 x1=2.75 c=-0.12); best v19-2004gv
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 16 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.18; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.1 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.32 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jma: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: C7 repeated activity; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 559.7+-7.7 mas, scan span 74 deg, 2-D=True; C10 offset 0.586" (18.2 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.3; Delta chi2(best SN - hot)=-0.2; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.4 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=3+-2 d (z=0.000), chi2 exp 9.2 / pl 9.7 (16 dof), 17 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-1.4 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=3+-2 d (z=0.000), chi2 exp 9.2 / pl 9.7 (16 dof), 17 post-peak points over 0 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.16 (white): Gaia G raw SF ratio 1.08 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.16 (139/1780 pairs)
- C2 PASS: off-nuclear photocentre shift 560 mas at PA 158 deg (99.2 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 102.4, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 FAIL: repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 episodes (flare peak 19 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.02; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.586+-0.032" (18.2 sigma); nucleus = PS1 objID 164041899918614675 (extended, PSF-Kron=0.55, 82 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.2 sigma, brightest -0.02 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.32 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=129); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmg: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 4.23); extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares); eRASS1 X-ray source at 9.6" (eRASS1 Dec 2019-Jun 2020 = 4.0 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 13.5+-1.4 mas, scan span 65 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b FAIL**: SN template preferred: XP S/N=16.2; Delta chi2(best SN - hot)=-200.2; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=13 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=141+-8 d (z=0.000), chi2 exp 17.0 / pl 42.6 (21 dof), 22 post-peak points over 259 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=13 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=141+-8 d (z=0.000), chi2 exp 17.0 / pl 42.6 (21 dof), 22 post-peak points over 259 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 4.23 (stochastic, AGN-like): Gaia G raw SF ratio 4.94 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 4.23 (20/1458 pairs)
- C2 PASS: off-nuclear photocentre shift 14 mas at PA 263 deg (10.7 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 6428.9, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 21 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.76; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 FAIL: strong long mid-IR echo in W1,W2 (favours a nuclear flare / dusty AGN or TDE): 5 visits 0.5-3 yr after peak; W1: max excess 88.2 sigma, brightest -1.49 mag vs pre-flare baseline; W2: max excess 92.7 sigma, brightest -1.73 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 9.6" (MLFlux1=8.11387768e-14)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmh: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 13 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 68.7+-0.8 mas, scan span 90 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.27+-0.20 (dereddened 0.06) -> T_bb=10151 K at z=0.100 (assumed 0.1); slope -1.01+-2.77 mag/100 d over 15 d, 12 epochs
- **N2b FAIL**: SN template preferred: XP S/N=36.8; Delta chi2(best SN - hot)=-101.2; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=1.6 (tde-pl, tau_rest=18 d, T=14611 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=32+-2 d (z=0.000), chi2 exp 68.2 / pl 89.0 (36 dof), 33 post-peak points over 79 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=1.6 (tde-pl, tau_rest=18 d, T=14611 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=32+-2 d (z=0.000), chi2 exp 68.2 / pl 89.0 (36 dof), 33 post-peak points over 79 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.96 (white): Gaia G raw SF ratio 1.22 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.96 (137/4385 pairs)
- C2 PASS: off-nuclear photocentre shift 69 mas at PA 137 deg (125.7 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 28.6, v19-2011ht)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 115 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.05; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.14 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmi: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 28.6+-1.8 mas, scan span 64 deg, 2-D=True; C10 offset 0.047" (1.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.4; Delta chi2(best SN - hot)=0.1; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=45 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=92+-6 d (z=0.000), chi2 exp 39.7 / pl 26.9 (16 dof), 17 post-peak points over 315 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=45 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=92+-6 d (z=0.000), chi2 exp 39.7 / pl 26.9 (16 dof), 17 post-peak points over 315 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (17/1238 pairs)
- C2 PASS: off-nuclear photocentre shift 29 mas at PA 62 deg (16.4 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 266.0, v19-2007uy)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 45 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.22; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.047+-0.032" (1.5 sigma); nucleus = PS1 objID 181442717787565434 (extended, PSF-Kron=1.12, 96 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 4 visits 0.5-3 yr after peak; W1: max excess 0.1 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 0.4 sigma, brightest -0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=90); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjc: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=PASS d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.92); extras: eRASS1 X-ray source at 3.0" (eRASS1 Dec 2019-Jun 2020 = 2.9 yr after the Gaia peak: late TDE X-rays or AGN); radio: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, 
- **N0 PASS**: 12 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 12.6+-0.9 mas, scan span 90 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.42+-0.18 (dereddened 0.01) -> T_bb=8822 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.5; Delta chi2(best SN - hot)=-0.2; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=30.1 (tde-pl, tau_rest=36 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=53+-3 d (z=0.000), chi2 exp 174.7 / pl 8.4 (24 dof), 26 post-peak points over 280 d
- **c PASS**: N4a: Delta chi2(best SN - TDE)=30.1 (tde-pl, tau_rest=36 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=53+-3 d (z=0.000), chi2 exp 174.7 / pl 8.4 (24 dof), 26 post-peak points over 280 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.92 (stochastic, AGN-like): Gaia G raw SF ratio 2.65 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.92 (28/1830 pairs)
- C2 PASS: off-nuclear photocentre shift 13 mas at PA 310 deg (15.0 sigma, permutation p=0.002)
- C3 PASS: CC: v19-1994i z=0.099, Delta chi2=131.9 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 86 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.35; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.1 sigma, brightest -0.08 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.13 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 3.0" (MLFlux1=1.30507164e-13)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjd: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.30); extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 75.5+-4.6 mas, scan span 80 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=3.12+-0.20 (dereddened 0.05) -> T_bb=3000 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.0; Delta chi2(best SN - hot)=-0.6; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.3 (tde-pl, tau_rest=62 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=63+-6 d (z=0.000), chi2 exp 55.8 / pl 137.4 (9 dof), 10 post-peak points over 100 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-1.3 (tde-pl, tau_rest=62 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=63+-6 d (z=0.000), chi2 exp 55.8 / pl 137.4 (9 dof), 10 post-peak points over 100 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.30 (stochastic, AGN-like): Gaia G raw SF ratio 2.43 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.30 (22/616 pairs)
- C2 PASS: off-nuclear photocentre shift 76 mas at PA 166 deg (16.4 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 38.9, v19-2008d)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 43 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.36; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.7 sigma, brightest -0.04 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.12 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kje: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 1.68); extras: none found
- **N0 PASS**: 6 Gaia G and 2 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 7.5+-2.6 mas, scan span 90 deg, 2-D=True; C10 offset 1.295" (30.9 sigma, sigma_major 0.042")
- **N2a INCONCLUSIVE**: BP-RP=1.01+-0.49 (dereddened 0.00) -> T_bb=5552 K at z=0.046 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.9; Delta chi2(best SN - hot)=-0.3; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: M_G,peak=-17.39 (spec-z 0.0463, host_z.csv:spec_desi_sdss; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.5 (tde-exp, tau_rest=34 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=34+-2 d (z=0.046), chi2 exp 194.8 / pl 196.1 (97 dof), 19 post-peak points over 193 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-2.5 (tde-exp, tau_rest=34 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=34+-2 d (z=0.046), chi2 exp 194.8 / pl 196.1 (97 dof), 19 post-peak points over 193 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 1.68 (stochastic, AGN-like): Gaia G raw SF ratio 2.48 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.53 (104/1516 pairs); ATLAS c SF ratio nan (10/480 pairs); ATLAS o SF ratio 1.68 (56/4932 pairs)
- C2 INCONCLUSIVE: shift 7.5+-2.6 mas (2.9 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2013ge z=0.046, Delta chi2=39.4 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 156 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 1.295+-0.042" = 1.22+-0.04 kpc at z=0.0463 (spec) (30.9 sigma); nucleus = PS1 objID 105121652450364088 (extended, PSF-Kron=1.03, 1 det, 1.30" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjg: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: eRASS1 X-ray source at 2.8" (eRASS1 Dec 2019-Jun 2020 = 2.4 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 31.9+-3.3 mas, scan span 71 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.66+-0.21 (dereddened 0.03) -> T_bb=7314 K at z=0.100 (assumed 0.1); slope +0.30+-0.66 mag/100 d over 66 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=0.0; Delta chi2(best SN - hot)=-25.3; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=6.3 (tde-pl, tau_rest=59 d, T=13496 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=78+-5 d (z=0.000), chi2 exp 16.3 / pl 63.3 (13 dof), 15 post-peak points over 95 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=6.3 (tde-pl, tau_rest=59 d, T=13496 K); C3 PASS | N4b: e-fold tau_rest=78+-5 d (z=0.000), chi2 exp 16.3 / pl 63.3 (13 dof), 15 post-peak points over 95 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.65 (white): Gaia G raw SF ratio 0.67 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.65 (25/713 pairs)
- C2 PASS: off-nuclear photocentre shift 32 mas at PA 241 deg (11.2 sigma, permutation p=0.002)
- C3 PASS: CC: v19-2011ht z=0.400, Delta chi2=130.1 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 32 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.2 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 2.8" (MLFlux1=2.64390614e-13)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjh: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 10.6+-2.7 mas, scan span 90 deg, 2-D=True; C10 offset 0.062" (2.0 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.49+-0.36 (dereddened 0.06) -> T_bb=8324 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=-0.0; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=1.6 (tde-exp, tau_rest=21 d, T=10492 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=30+-2 d (z=0.000), chi2 exp 9.9 / pl 12.8 (14 dof), 15 post-peak points over 52 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=1.6 (tde-exp, tau_rest=21 d, T=10492 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=30+-2 d (z=0.000), chi2 exp 9.9 / pl 12.8 (14 dof), 15 post-peak points over 52 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.92 (white): Gaia G raw SF ratio 1.37 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.92 (31/1047 pairs)
- C2 PASS: off-nuclear photocentre shift 11 mas at PA 344 deg (7.4 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.2 (SALT3 x1=1.18 c=0.15); best v19-2011fu
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 30 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.26; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.062+-0.032" (2.0 sigma); nucleus = PS1 objID 73533083679876595 (extended, PSF-Kron=0.60, 63 det, 0.06" from the Gaia position)
- C13 INCONCLUSIVE: 1 NEOWISE-R visits: 0 pre-flare, 0 in 0.5-3 yr after peak, 0 late: no usable baseline/echo window
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=15); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjj: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=PASS c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 20.8+-3.3 mas, scan span 70 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=0.04+-0.06 (dereddened 0.07) -> T_bb=12435 K at z=0.041 (spec); slope +3.30+-0.58 mag/100 d over 30 d, 4 epochs
- **N2b FAIL**: SN template preferred: XP S/N=53.6; Delta chi2(best SN - hot)=-434.2; blackbody best T=8000 K
- **N3 PASS**: M_G,peak=-19.19 (spec-z 0.0406, 6dFGS 35915 (GALAXY); brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-20.1 (tde-exp, tau_rest=24 d, T=12320 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=29+-1 d (z=0.041), chi2 exp 8.0 / pl 25.8 (13 dof), 14 post-peak points over 64 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-20.1 (tde-exp, tau_rest=24 d, T=12320 K); C3 PASS | N4b: e-fold tau_rest=29+-1 d (z=0.041), chi2 exp 8.0 / pl 25.8 (13 dof), 14 post-peak points over 64 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (9/502 pairs)
- C2 PASS: off-nuclear photocentre shift 21 mas at PA 355 deg (13.1 sigma, permutation p=0.002)
- C3 PASS: CC: v19-2009ip z=0.041, Delta chi2=20.5 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 48 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.08; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.2 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjk: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 371.4+-86.7 mas, scan span 11 deg, 2-D=False; C10 offset 0.322" (3.5 sigma, sigma_major 0.092")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.38+-0.00 (dereddened 0.18) -> T_bb=9201 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b FAIL**: SN template preferred: XP S/N=16.4; Delta chi2(best SN - hot)=-131.7; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.0 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=6+-16 d (z=0.000), chi2 exp 99.2 / pl 98.9 (24 dof), 25 post-peak points over 283 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.0 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=6+-16 d (z=0.000), chi2 exp 99.2 / pl 98.9 (24 dof), 25 post-peak points over 283 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.88 (white): Gaia G raw SF ratio 1.04 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.88 (35/1752 pairs)
- C2 INCONCLUSIVE: flare transits span only 11 deg of scan angle (1-D constraint)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 22639.1, v19-2008d)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 14 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.08; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.322+-0.092" (3.5 sigma); nucleus = PS1 objID 198610683474740982 (extended, PSF-Kron=0.58, 74 det, 0.05" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.3 sigma, brightest +0.01 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.10 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=135); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjl: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.94); extras: none found
- **N0 PASS**: 4 Gaia G and 24 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 88.8+-5.6 mas, scan span 76 deg, 2-D=True; C10 offset 0.094" (2.9 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=5.4; Delta chi2(best SN - hot)=-0.8; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-29.1 (tde-exp, tau_rest=17 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=25+-1 d (z=0.000), chi2 exp 126.3 / pl 134.8 (107 dof), 19 post-peak points over 39 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-29.1 (tde-exp, tau_rest=17 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=25+-1 d (z=0.000), chi2 exp 126.3 / pl 134.8 (107 dof), 19 post-peak points over 39 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.94 (stochastic, AGN-like): Gaia G raw SF ratio 3.19 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.94 (21/461 pairs); ATLAS c SF ratio nan (9/801 pairs); ATLAS o SF ratio 1.24 (60/4659 pairs)
- C2 PASS: off-nuclear photocentre shift 89 mas at PA 7 deg (21.8 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=2.3 (SALT3 x1=-0.41 c=-0.04); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 162 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.094+-0.032" (2.9 sigma); nucleus = PS1 objID 132032279238707930 (extended, PSF-Kron=0.88, 68 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.05 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=28); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjm: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=PASS c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 85.6+-2.6 mas, scan span 73 deg, 2-D=True; C10 offset 0.094" (3.0 sigma, sigma_major 0.032")
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=0.45+-0.08 (dereddened 0.02) -> T_bb=8108 K at z=0.031 (spec); slope +5.73+-0.68 mag/100 d over 28 d, 2 epochs
- **N2b FAIL**: SN template preferred: XP S/N=27.0; Delta chi2(best SN - hot)=-73.0; blackbody best T=10000 K
- **N3 PASS**: M_G,peak=-19.13 (spec-z 0.0308, host_z.csv:spec_sdss_dr18; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=19 d, T=13947 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=22+-1 d (z=0.031), chi2 exp 131.2 / pl 141.6 (136 dof), 22 post-peak points over 516 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=19 d, T=13947 K); C3 PASS | N4b: e-fold tau_rest=22+-1 d (z=0.031), chi2 exp 131.2 / pl 141.6 (136 dof), 22 post-peak points over 516 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.44 (white): Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (14/1080 pairs); ATLAS c SF ratio nan (5/390 pairs); ATLAS o SF ratio 1.44 (95/8686 pairs)
- C2 PASS: off-nuclear photocentre shift 86 mas at PA 209 deg (38.6 sigma, permutation p=0.002)
- C3 PASS: CC: v19-2009ip z=0.031, Delta chi2=27.8 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 86 sigma); ATLAS baseline S/N>5 fraction 0.000 of 189 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.00; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.094+-0.032" = 0.06+-0.02 kpc at z=0.0308 (spec) (3.0 sigma); nucleus = PS1 objID 182092046667869806 (extended, PSF-Kron=1.72, 70 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.7 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess 1.6 sigma, brightest -0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=113); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjn: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 309.4+-5.7 mas, scan span 88 deg, 2-D=True; C10 offset 0.302" (9.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.00+-0.18 (dereddened 0.26) -> T_bb=13873 K at z=0.100 (assumed 0.1); slope -78.57+-495.48 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=2.7; Delta chi2(best SN - hot)=-3.5; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.2 (tde-pl, tau_rest=15 d, T=10004 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=22+-1 d (z=0.000), chi2 exp 2.4 / pl 2.4 (5 dof), 6 post-peak points over 30 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.2 (tde-pl, tau_rest=15 d, T=10004 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=22+-1 d (z=0.000), chi2 exp 2.4 / pl 2.4 (5 dof), 6 post-peak points over 30 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (6/130 pairs)
- C2 PASS: off-nuclear photocentre shift 309 mas at PA 301 deg (91.7 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=0.9 (SALT3 x1=-5.00 c=-0.15); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 61 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.02; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.302+-0.032" (9.5 sigma); nucleus = PS1 objID 121640400951616943 (extended, PSF-Kron=1.27, 56 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.9 sigma, brightest +0.03 mag vs pre-flare baseline; W2: max excess -0.2 sigma, brightest +0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=161); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjo: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 10.6+-3.1 mas, scan span 87 deg, 2-D=True; C10 offset 0.034" (1.1 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.5; Delta chi2(best SN - hot)=-0.0; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.3 (tde-exp, tau_rest=243 d, T=10533 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=68+-10 d (z=0.000), chi2 exp 3.8 / pl 2.8 (7 dof), 8 post-peak points over 0 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.3 (tde-exp, tau_rest=243 d, T=10533 K); C3 PASS | N4b: e-fold tau_rest=68+-10 d (z=0.000), chi2 exp 3.8 / pl 2.8 (7 dof), 8 post-peak points over 0 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.46 (white): Gaia G raw SF ratio 2.38 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.46 (157/1365 pairs)
- C2 PASS: off-nuclear photocentre shift 11 mas at PA 325 deg (7.5 sigma, permutation p=0.002)
- C3 PASS: CC: v19-2016x z=0.034, Delta chi2=25.0 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 21 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.48; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.034+-0.032" (1.1 sigma); nucleus = PS1 objID 85930139936865884 (extended, PSF-Kron=1.03, 70 det, 0.04" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=130); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2018mww: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=PASS c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 20.5+-5.3 mas, scan span 87 deg, 2-D=True; C10 offset 0.110" (3.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.73+-0.51 (dereddened 0.01) -> T_bb=6914 K at z=0.094 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.3; Delta chi2(best SN - hot)=-0.1; blackbody best T=10000 K
- **N3 PASS**: M_G,peak=-18.77 (spec-z 0.0944, host_z.csv:spec_sdss_dr18; brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.6 (tde-pl, tau_rest=51 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=60+-9 d (z=0.094), chi2 exp 20.1 / pl 36.3 (14 dof), 13 post-peak points over 92 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.6 (tde-pl, tau_rest=51 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=60+-9 d (z=0.094), chi2 exp 20.1 / pl 36.3 (14 dof), 13 post-peak points over 92 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.97 (white): Gaia G raw SF ratio 2.16 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.97 (76/2150 pairs)
- C2 FAIL: offset constrained below 100 mas (|s|=21+2x5 mas): nuclear
- C3 PASS: CC: v19-2006aa z=0.094, Delta chi2=10.8 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 13 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.16; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.110+-0.032" = 0.20+-0.06 kpc at z=0.0944 (spec) (3.5 sigma); nucleus = PS1 objID 164841968849539204 (extended, PSF-Kron=1.09, 85 det, 0.10" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 0.1 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=115); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2019abbc: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares)
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 29.3+-4.2 mas, scan span 89 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b FAIL**: SN template preferred: XP S/N=8.9; Delta chi2(best SN - hot)=-69.9; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-12.4 (tde-pl, tau_rest=27 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=51+-6 d (z=0.000), chi2 exp 29.6 / pl 10.2 (14 dof), 15 post-peak points over 96 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-12.4 (tde-pl, tau_rest=27 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=51+-6 d (z=0.000), chi2 exp 29.6 / pl 10.2 (14 dof), 15 post-peak points over 96 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.17 (white): Gaia G raw SF ratio 1.57 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.17 (59/1323 pairs)
- C2 PASS: off-nuclear photocentre shift 29 mas at PA 104 deg (10.5 sigma, permutation p=0.002)
- C3 PASS: CC: v19-2009iz z=0.400, Delta chi2=34.4 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 26 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.56; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 FAIL: strong long mid-IR echo in W1,W2 (favours a nuclear flare / dusty AGN or TDE): 5 visits 0.5-3 yr after peak; W1: max excess 10.1 sigma, brightest -0.41 mag vs pre-flare baseline; W2: max excess 13.1 sigma, brightest -0.59 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gw: insufficient data
- nuclear=YES; a=FAIL b=FAIL c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 FAIL**: 1 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 13.3+-60.8 mas, scan span 85 deg, 2-D=True; C10 offset 0.040" (1.2 sigma, sigma_major 0.063")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.52+-0.00 (dereddened 0.04) -> T_bb=7697 K at z=0.041 (spec); 1 epoch(s)
- **N2b FAIL**: cool blackbody: XP S/N=9.7; Delta chi2(best SN - hot)=41.0; blackbody best T=6000 K
- **N3 FAIL**: M_G,peak=-16.84 (spec-z 0.0408, 6dFGS 28172 (GALAXY); brightest Gaia transit, no K-correction)
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.1 (tde-pl, tau_rest=10 d, T=49997 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=4+-8 d (z=0.041), chi2 exp 12.2 / pl 13.9 (13 dof), 12 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-0.1 (tde-pl, tau_rest=10 d, T=49997 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=4+-8 d (z=0.041), chi2 exp 12.2 / pl 13.9 (13 dof), 12 post-peak points over 0 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts)
- C2 INCONCLUSIVE: offset 13+-61 mas, 1.6 sigma, p_perm=nan, LOO min 1.3 sigma
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 15942.5, v19-2008d)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 6 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.03; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.040+-0.036" = 0.03+-0.03 kpc at z=0.0408 (spec) (1.2 sigma); nucleus = PS1 objID 78780717758534984 (extended, PSF-Kron=1.68, 43 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.4 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015hc: insufficient data
- position unconstrained (no C2/C10 nuclear or off-nuclear result) | nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 1.79); extras: none found
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 shift 2370.4+-1766.5 mas, scan span 4 deg, 2-D=False; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.1; Delta chi2(best SN - hot)=1.9; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-7.9 (tde-pl, tau_rest=10 d, T=22587 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=2+-7 d (z=0.000), chi2 exp 26.3 / pl 25.8 (32 dof), 33 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-7.9 (tde-pl, tau_rest=10 d, T=22587 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=2+-7 d (z=0.000), chi2 exp 26.3 / pl 25.8 (32 dof), 33 post-peak points over 0 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 1.79 (stochastic, AGN-like): Gaia G raw SF ratio 1.60 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.79 (81/2875 pairs)
- C2 INCONCLUSIVE: flare transits span only 4 deg of scan angle (1-D constraint)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 19.6, v19-2013df)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 22 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.17; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.9 sigma, brightest -0.07 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.06 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmb: insufficient data
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.08); extras: none found
- **N0 FAIL**: 2 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 shift 3078.0+-199.2 mas, scan span 2 deg, 2-D=False; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.8; Delta chi2(best SN - hot)=-8.2; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no host redshift (C4: timed out after 180 s)
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.7 (tde-pl, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=2+-4 d (z=0.000), chi2 exp 296.0 / pl 295.8 (35 dof), 36 post-peak points over 220 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-1.7 (tde-pl, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=2+-4 d (z=0.000), chi2 exp 296.0 / pl 295.8 (35 dof), 36 post-peak points over 220 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.08 (stochastic, AGN-like): Gaia G raw SF ratio 2.16 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.08 (79/3129 pairs)
- C2 INCONCLUSIVE: flare transits span only 2 deg of scan angle (1-D constraint)
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 34.2, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 15 sigma)
- C9 PASS: no AGN indicator: no AllWISE source; no Milliquas match
- C10 INCONCLUSIVE: no Pan-STARRS DR2 object within 3" (no nucleus position)
- C13 INCONCLUSIVE: no usable W1/W2 photometry
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

