# Nuclear-transient (TDE / AGN flare) classification of the channel-21 Gaia DR4 archival transients

Run 2026-12-19 14:59 UTC.  Rules pre-registered in archsn/NUCLEAR_PLAN.md; code archsn/nuclearcheck.py (reuses sncheck.py C1-C15).  UNAVAILABLE = lookup failed, never a negative result.  No object is called 'not a TDE' for lack of data.  Labels are photometric; a classification needs a spectrum.

Criteria: a = hot, nearly constant colour (Gaia BP-RP of the transient and/or epoch XP blackbody); b = peak M_G -18 to -22; c = TDE model beats SN templates with a slow decline; d = single event, quiet non-stochastic baseline; e = no host AGN indicator.

| label | n |
|---|---|
| strong TDE candidate | 0 |
| AGN flare | 2 |
| ambiguous nuclear transient | 15 |
| nuclear, SN-consistent | 15 |
| off-nuclear (see sncheck) | 17 |
| insufficient data | 2 |

| object | label | nuclear | a | b | c | d | e | BP-RP / T_col | colour slope (mag/100 d) | XP dchi2 SN-hot / T_bb | M_G | dchi2 SN-TDE / tau_rest | C2 shift (mas) | C10 offset (") | AGN indicators |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AT 2015gv | AGN flare | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | 0.15 / 11534 | 0.26+-0.27 | -0.3 / 15000 | - | 0.2 / 21 | 2.9+-1.2 | 0.028+-0.032 | Milliquas (A) stochastic baseline (SF ratio 3.45) |
| AT 2016jmd | AGN flare | YES | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | FAIL | - / - | -+-- | - / - | - | -24.1 / 10 | 2.1+-3.6 | 0.015+-0.032 | Milliquas (N) stochastic baseline (SF ratio 2.12) |
| AT 2014ig | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | -0.11 / 16587 | -+-- | 0.0 / 15000 | - | 3.5 / 19 | -+-- | -+-- | - |
| AT 2015gi | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.61 / 7346 | 0.46+-0.84 | 0.2 / 12500 | - | 4.1 / 61 | -+-- | -+-- | - |
| AT 2015gp | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -0.1 / 40000 | - | -1.8 / 10 | -+-- | -+-- | - |
| AT 2015gq | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -7.6 / 8000 | - | 4.5 / 56 | -+-- | -+-- | - |
| AT 2015gu | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 25000 | - | 0.4 / 60 | 5.3+-6.6 | -+-- | - |
| AT 2015gx | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.11 / 12122 | -+-- | -0.0 / 12500 | - | -4.0 / 47 | 8.7+-1.5 | -+-- | - |
| AT 2015gy | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.65 / 8078 | -+-- | -0.1 / 8000 | - | 9.9 / 49 | -+-- | -+-- | - |
| AT 2016jly | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -5.3 / 10000 | - | -0.4 / 89 | -+-- | -+-- | - |
| AT 2016jme | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 2.9 / 40000 | - | -0.0 / 80 | 1.0+-3.9 | 0.010+-0.032 | - |
| AT 2017kjc | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | PASS | INCONCLUSIVE | PASS | 0.42 / 8822 | -+-- | -0.2 / 15000 | - | 30.1 / 36 | -+-- | -+-- | - |
| AT 2017kje | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 1.01 / 5837 | -+-- | -0.2 / 6000 | - | -1.5 / 25 | -+-- | -+-- | stochastic baseline (SF ratio 1.68) |
| AT 2017kjf | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -22.4 / 10000 | - | -0.1 / 26 | 1.6+-7.9 | 0.001+-0.032 | - |
| AT 2017kji | ambiguous nuclear transient | YES | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -9.3 / 8000 | - | 3.9 / 24 | 4.7+-5.7 | 0.037+-0.032 | - |
| AT 2017kjo | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -0.0 / 8000 | - | -0.3 / 243 | -+-- | -+-- | - |
| AT 2018mww | ambiguous nuclear transient | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.73 / 6914 | -+-- | 0.0 / 12500 | - | -0.6 / 51 | -+-- | -+-- | - |
| AT 2015gn | nuclear, SN-consistent | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.30 / 9886 | -27.00+-779.68 | -11.0 / 12500 | - | 0.2 / 25 | -+-- | -+-- | - |
| AT 2015go | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | -0.33 / 26410 | 4.48+-0.77 | 0.4 / 20000 | - | 2.3 / 10 | 3.0+-0.9 | -+-- | stochastic baseline (SF ratio 1.60) |
| AT 2015gr | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.97 / 5966 | -6.52+-6.63 | -2.1 / 8000 | - | 0.1 / 128 | 3.1+-1.4 | 0.027+-0.032 | - |
| AT 2015ha | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 0.15 / 11584 | 0.44+-0.28 | -43.0 / 8000 | - | 3.9 / 56 | -+-- | -+-- | C7 repeated activity |
| AT 2015hc | nuclear, SN-consistent | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | - / - | -+-- | 1.9 / 10000 | - | -7.9 / 10 | -+-- | -+-- | - |
| AT 2016jlx | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.66 / 7342 | -7.66+-7.51 | -37.0 / 15000 | - | -2.0 / 14 | -+-- | -+-- | - |
| AT 2016jlz | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | FAIL | 0.89 / 6271 | -0.73+-0.54 | -12.7 / 6000 | - | -5.9 / 62 | 4.8+-2.5 | -+-- | AllWISE W1-W2=0.97 |
| AT 2016jmc | nuclear, SN-consistent | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | - / - | -+-- | -3.5 / 40000 | - | 4.5 / 18 | -+-- | -+-- | - |
| AT 2016jmf | nuclear, SN-consistent | YES | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.20 / 10873 | -125.91+-164.23 | -41.0 / 15000 | - | 1.2 / 10 | 8.2+-3.3 | 0.002+-0.032 | - |
| AT 2016jmg | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -200.2 / 6000 | - | -0.2 / 13 | -+-- | -+-- | - |
| AT 2016jmh | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.27 / 10151 | -1.01+-2.77 | -101.2 / 15000 | - | 1.6 / 17 | -+-- | -+-- | - |
| AT 2017kjg | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | 0.66 / 7314 | 0.30+-0.66 | -25.3 / 6000 | - | 6.3 / 59 | -+-- | -+-- | - |
| AT 2017kjl | nuclear, SN-consistent | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | - / - | -+-- | -0.8 / 12500 | - | -29.1 / 17 | -+-- | -+-- | - |
| AT 2017kjm | nuclear, SN-consistent | UNKNOWN | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.45 / 8108 | 5.73+-0.68 | -37.5 / 12500 | - | -12.3 / 19 | -+-- | -+-- | - |
| AT 2017kjn | nuclear, SN-consistent | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.00 / 13873 | -78.57+-495.48 | -3.5 / 6000 | - | -2.2 / 15 | -+-- | -+-- | - |
| AT 2014ih | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | PASS | PASS | 1.88 / 3780 | -+-- | -14.2 / 6000 | - | -2.2 / 10 | 241.8+-6.4 | 0.241+-0.032 | - |
| AT 2014ii | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -15.2 / 40000 | - | -0.9 / 54 | 62.6+-4.3 | 0.078+-0.032 | - |
| AT 2014ij | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 20000 | - | 0.1 / 56 | 67.1+-10.3 | 0.068+-0.032 | - |
| AT 2014ik | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | -0.0 / 10000 | - | 1.0 / 32 | 103.1+-9.9 | -+-- | - |
| AT 2015gj | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -4.8 / 12500 | - | 0.2 / 71 | 9.5+-2.4 | 0.254+-0.032 | - |
| AT 2015gs | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.6 / 10000 | - | -0.3 / 10 | 13.6+-5.0 | 0.014+-0.032 | - |
| AT 2015gt | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | 0.0 / 15000 | - | -0.2 / 34 | 11.1+-4.2 | -+-- | - |
| AT 2015gz | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.63 / 7490 | 14.78+-282.09 | -103.9 / 10000 | - | -11.1 / 10 | 277.5+-8.6 | 0.276+-0.033 | - |
| AT 2015hb | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | - / - | -+-- | -0.2 / 8000 | - | 0.5 / 20 | 64.7+-10.5 | 0.055+-0.032 | - |
| AT 2016jlw | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.44 / 8702 | 239.28+-715.01 | -0.8 / 8000 | - | -0.0 / 59 | 53.3+-2.1 | -+-- | - |
| AT 2016jma | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | FAIL | FAIL | PASS | - / - | -+-- | -0.2 / 10000 | - | -1.4 / 10 | 559.7+-7.7 | 0.586+-0.032 | C7 repeated activity |
| AT 2016jmi | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | - / - | -+-- | 0.1 / 10000 | - | -0.9 / 45 | 28.6+-1.8 | 0.047+-0.032 | - |
| AT 2017kjd | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | FAIL | PASS | 3.12 / 3000 | -+-- | -0.6 / 10000 | - | -1.3 / 62 | 75.5+-4.6 | -+-- | stochastic baseline (SF ratio 2.30) |
| AT 2017kjh | off-nuclear (see sncheck) | OFF | INCONCLUSIVE | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.49 / 8324 | -+-- | -0.0 / 6000 | - | 1.6 / 21 | 10.6+-2.7 | 0.062+-0.032 | - |
| AT 2017kjj | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.04 / 13142 | 3.30+-0.58 | -337.6 / 10000 | - | -24.1 / 23 | 20.8+-3.3 | -+-- | - |
| AT 2017kjk | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | INCONCLUSIVE | PASS | PASS | 0.38 / 9201 | -+-- | -131.7 / 15000 | - | -0.0 / 10 | 371.4+-86.7 | 0.322+-0.092 | - |
| AT 2019abbc | off-nuclear (see sncheck) | OFF | FAIL | INCONCLUSIVE | FAIL | PASS | PASS | - / - | -+-- | -69.9 / 6000 | - | -12.4 / 27 | 29.3+-4.2 | -+-- | - |
| AT 2015gw | insufficient data | UNKNOWN | FAIL | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | 0.52 / 7697 | -+-- | -202.6 / 6000 | - | -0.1 / 10 | -+-- | -+-- | - |
| AT 2016jmb | insufficient data | UNKNOWN | INCONCLUSIVE | INCONCLUSIVE | FAIL | INCONCLUSIVE | PASS | - / - | -+-- | -8.2 / 40000 | - | -1.7 / 10 | -+-- | -+-- | - |

## Details

### AT 2015gv: AGN flare
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=FAIL; AGN host indicators: Milliquas (A); variability: stochastic baseline (SF ratio 3.45); extras: weak NEOWISE mid-IR excess
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 2.9+-1.2 mas, scan span 90 deg, 2-D=True; C10 offset 0.028" (0.9 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.15+-0.19 (dereddened 0.02) -> T_bb=11534 K at z=0.100 (assumed 0.1); slope +0.26+-0.27 mag/100 d over 162 d, 4 epochs
- **N2b INCONCLUSIVE**: XP S/N=7.5; Delta chi2(best SN - hot)=-0.3; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=21 d, T=15435 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=229+-38 d (z=0.000), chi2 exp 204.1 / pl 331.0 (10 dof), 11 post-peak points over 323 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=21 d, T=15435 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=229+-38 d (z=0.000), chi2 exp 204.1 / pl 331.0 (10 dof), 11 post-peak points over 323 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 3.45 (stochastic, AGN-like): Gaia G raw SF ratio 4.35 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 3.45 (72/939 pairs)
- C2 INCONCLUSIVE: shift 2.9+-1.2 mas (2.4 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.1 (SALT3 x1=-2.39 c=-0.04); best nugent-sn2n
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 31 sigma)
- C9 FAIL: AGN indicator(s): Milliquas match (type A)
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.028+-0.032" (0.9 sigma); nucleus = PS1 objID 138531573954152475 (extended, PSF-Kron=0.89, 67 det, 0.03" from the Gaia position)
- C13 INCONCLUSIVE: weak or short mid-IR excess (SNe IIn can also show this): 5 visits 0.5-3 yr after peak; W1: max excess 15.5 sigma, brightest -0.64 mag vs pre-flare baseline; W2: max excess 8.2 sigma, brightest -0.69 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray); classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmd: AGN flare
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=FAIL; AGN host indicators: Milliquas (N); variability: stochastic baseline (SF ratio 2.12); extras: eRASS1 X-ray source at 6.2" (eRASS1 Dec 2019-Jun 2020 = 3.1 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 2.1+-3.6 mas, scan span 89 deg, 2-D=True; C10 offset 0.015" (0.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: xpfit: no flare transits inside the template phase window
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-24.1 (tde-exp, tau_rest=10 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=249+-52 d (z=0.000), chi2 exp 42.3 / pl 51.4 (14 dof), 16 post-peak points over 470 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-24.1 (tde-exp, tau_rest=10 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=249+-52 d (z=0.000), chi2 exp 42.3 / pl 51.4 (14 dof), 16 post-peak points over 470 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 2.12 (stochastic, AGN-like): Gaia G raw SF ratio 2.72 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 2.12 (177/1657 pairs)
- C2 INCONCLUSIVE: shift 2.1+-3.6 mas (0.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 PASS: CC: v19-2004et z=0.245, Delta chi2=71.0 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma)
- C9 FAIL: AGN indicator(s): Milliquas match (type N)
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.015+-0.032" (0.5 sigma); nucleus = PS1 objID 145301838346013710 (extended, PSF-Kron=0.51, 55 det, 0.02" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 6.2" (MLFlux1=4.52221776e-14)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray); classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ig: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=-0.11+-0.30 (dereddened 0.02) -> T_bb=16587 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.1; Delta chi2(best SN - hot)=0.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=3.5 (tde-pl, tau_rest=19 d, T=12892 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=29+-1 d (z=0.000), chi2 exp 21.5 / pl 21.7 (28 dof), 28 post-peak points over 90 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=3.5 (tde-pl, tau_rest=19 d, T=12892 K); C3 PASS | N4b: e-fold tau_rest=29+-1 d (z=0.000), chi2 exp 21.5 / pl 21.7 (28 dof), 28 post-peak points over 90 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 1.22 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-1998bw z=0.010, Delta chi2=18.8 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 87 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.18; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.0 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.10 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gi: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: radio: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, 
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.61+-0.23 (dereddened 0.02) -> T_bb=7346 K at z=0.067 (spec); slope +0.46+-0.84 mag/100 d over 58 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=1.6; Delta chi2(best SN - hot)=0.2; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=4.1 (tde-exp, tau_rest=61 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=72+-3 d (z=0.067), chi2 exp 145.4 / pl 115.6 (111 dof), 26 post-peak points over 268 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=4.1 (tde-exp, tau_rest=61 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=72+-3 d (z=0.067), chi2 exp 145.4 / pl 115.6 (111 dof), 26 post-peak points over 268 d
- **SF INCONCLUSIVE**: SF ratio 0.97 looks white but the baseline noise (5.4 uJy) is too large to detect AGN-level variability (< 0.05 x host 25.5 uJy needed): Gaia G raw SF ratio 4.47 (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (7/880 pairs); ATLAS o SF ratio 0.97 (183/22738 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2016gkg z=0.010, Delta chi2=153.3 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 290 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.035" from the nucleus; nucleus = PS1 objID 172862083373022360 (extended, PSF-Kron=1.45, 74 det, 0.04" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.2 sigma, brightest -0.10 mag vs pre-flare baseline; W2: max excess 2.1 sigma, brightest -0.22 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=104); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gp: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.4; Delta chi2(best SN - hot)=-0.1; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.8 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=25+-4 d (z=0.107), chi2 exp 61.0 / pl 82.1 (16 dof), 17 post-peak points over 33 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-1.8 (tde-exp, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=25+-4 d (z=0.107), chi2 exp 61.0 / pl 82.1 (16 dof), 17 post-peak points over 33 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 1.51 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 479.7, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 23 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.08; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.020" from the nucleus; nucleus = PS1 objID 142142628394420244 (extended, PSF-Kron=0.86, 85 det, 0.02" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.0 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 0.1 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=52); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gq: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.1; Delta chi2(best SN - hot)=-7.6; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=4.5 (tde-exp, tau_rest=56 d, T=49998 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=53+-3 d (z=0.119), chi2 exp 31.8 / pl 51.0 (42 dof), 18 post-peak points over 100 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=4.5 (tde-exp, tau_rest=56 d, T=49998 K); C3 PASS | N4b: e-fold tau_rest=53+-3 d (z=0.119), chi2 exp 31.8 / pl 51.0 (42 dof), 18 post-peak points over 100 d
- **SF INCONCLUSIVE**: SF ratio 1.03 looks white but the baseline noise (9.0 uJy) is too large to detect AGN-level variability (< 0.05 x host 21.7 uJy needed): Gaia G raw SF ratio 1.52 (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (1/889 pairs); ATLAS o SF ratio 1.03 (92/13848 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2011bm z=0.010, Delta chi2=44.9 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 30 sigma); ATLAS baseline S/N>5 fraction 0.000 of 237 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.28; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gu: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: eRASS1 X-ray source at 2.0" (eRASS1 Dec 2019-Jun 2020 = 4.6 yr after the Gaia peak: late TDE X-rays or AGN)
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 5.3+-6.6 mas, scan span 85 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.4; Delta chi2(best SN - hot)=0.0; blackbody best T=25000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 11 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.65+-0.40 (dereddened 0.01) -> T_bb=8078 K at z=0.203 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=1.0; Delta chi2(best SN - hot)=-0.1; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=9.9 (tde-exp, tau_rest=49 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=57+-4 d (z=0.203), chi2 exp 34.0 / pl 46.1 (39 dof), 41 post-peak points over 112 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=9.9 (tde-exp, tau_rest=49 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=57+-4 d (z=0.203), chi2 exp 34.0 / pl 46.1 (39 dof), 41 post-peak points over 112 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.39 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2006aa z=0.265, Delta chi2=544.4 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 18 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.76; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.025" from the nucleus; nucleus = PS1 objID 179281591971175843 (extended, PSF-Kron=0.41, 58 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.0 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=149); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jly: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=7.5; Delta chi2(best SN - hot)=-5.3; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.4 (tde-exp, tau_rest=89 d, T=10011 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=64+-9 d (z=0.000), chi2 exp 17.2 / pl 37.0 (18 dof), 17 post-peak points over 20 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.4 (tde-exp, tau_rest=89 d, T=10011 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=64+-9 d (z=0.000), chi2 exp 17.2 / pl 37.0 (18 dof), 17 post-peak points over 20 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.69 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.1 (SALT3 x1=2.75 c=-0.12); best v19-2004gv
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 16 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.18; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.1 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.32 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jme: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 1.0+-3.9 mas, scan span 71 deg, 2-D=True; C10 offset 0.010" (0.3 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.5; Delta chi2(best SN - hot)=2.9; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.0 (tde-pl, tau_rest=80 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=69+-10 d (z=0.107), chi2 exp 120.5 / pl 129.8 (128 dof), 31 post-peak points over 58 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.0 (tde-pl, tau_rest=80 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=69+-10 d (z=0.107), chi2 exp 120.5 / pl 129.8 (128 dof), 31 post-peak points over 58 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.03 (white): Gaia G raw SF ratio 1.30 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.90 (42/1871 pairs); ATLAS c SF ratio nan (3/638 pairs); ATLAS o SF ratio 1.03 (156/15914 pairs)
- C2 INCONCLUSIVE: shift 1.0+-3.9 mas (0.3 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 149.4, v19-asassn14jb)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 10 sigma); ATLAS baseline S/N>5 fraction 0.000 of 246 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.010+-0.032" (0.3 sigma); nucleus = PS1 objID 142482388556383595 (extended, PSF-Kron=0.89, 66 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.9 sigma, brightest -0.07 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.12 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=46); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjc: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=PASS d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: eRASS1 X-ray source at 3.0" (eRASS1 Dec 2019-Jun 2020 = 2.9 yr after the Gaia peak: late TDE X-rays or AGN); radio: VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): VLASS1=1, FIRST=0, 
- **N0 PASS**: 12 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.42+-0.18 (dereddened 0.01) -> T_bb=8822 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.5; Delta chi2(best SN - hot)=-0.2; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=30.1 (tde-pl, tau_rest=36 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=53+-3 d (z=0.000), chi2 exp 174.7 / pl 8.4 (24 dof), 26 post-peak points over 280 d
- **c PASS**: N4a: Delta chi2(best SN - TDE)=30.1 (tde-pl, tau_rest=36 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=53+-3 d (z=0.000), chi2 exp 174.7 / pl 8.4 (24 dof), 26 post-peak points over 280 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.65 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-1994i z=0.099, Delta chi2=131.9 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 86 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.35; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.1 sigma, brightest -0.08 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.13 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 3.0" (MLFlux1=1.30507164e-13)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kje: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 1.68); extras: none found
- **N0 PASS**: 6 Gaia G and 2 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=1.01+-0.49 (dereddened 0.00) -> T_bb=5837 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.9; Delta chi2(best SN - hot)=-0.2; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.5 (tde-exp, tau_rest=25 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=36+-2 d (z=0.000), chi2 exp 194.8 / pl 196.1 (97 dof), 19 post-peak points over 193 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-1.5 (tde-exp, tau_rest=25 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=36+-2 d (z=0.000), chi2 exp 194.8 / pl 196.1 (97 dof), 19 post-peak points over 193 d
- **SF FAIL**: max SF(>100 d)/SF(short) = 1.68 (stochastic, AGN-like): Gaia G raw SF ratio 2.48 (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (10/480 pairs); ATLAS o SF ratio 1.68 (56/4932 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-4.6 (SALT3 x1=1.62 c=0.93); best v19-2013ge
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 156 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.13; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 1.301" from the nucleus; nucleus = PS1 objID 105121652450364088 (extended, PSF-Kron=1.03, 1 det, 1.30" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjf: ambiguous nuclear transient
- nuclear=YES; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 1.6+-7.9 mas, scan span 78 deg, 2-D=True; C10 offset 0.001" (0.0 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=15.2; Delta chi2(best SN - hot)=-22.4; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2017kjo: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: weak NEOWISE mid-IR excess
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.5; Delta chi2(best SN - hot)=-0.0; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.3 (tde-exp, tau_rest=243 d, T=10533 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=68+-10 d (z=0.000), chi2 exp 3.8 / pl 2.8 (7 dof), 8 post-peak points over 0 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.3 (tde-exp, tau_rest=243 d, T=10533 K); C3 PASS | N4b: e-fold tau_rest=68+-10 d (z=0.000), chi2 exp 3.8 / pl 2.8 (7 dof), 8 post-peak points over 0 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.38 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2016x z=0.034, Delta chi2=25.0 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 21 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.48; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.037" from the nucleus; nucleus = PS1 objID 85930139936865884 (extended, PSF-Kron=1.03, 70 det, 0.04" from the Gaia position)
- C13 INCONCLUSIVE: weak or short mid-IR excess (SNe IIn can also show this): 5 visits 0.5-3 yr after peak; W1: max excess 4.6 sigma, brightest -0.23 mag vs pre-flare baseline; W2: max excess 2.1 sigma, brightest -0.25 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=130); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2018mww: ambiguous nuclear transient
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.73+-0.51 (dereddened 0.01) -> T_bb=6914 K at z=0.094 (spec); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.3; Delta chi2(best SN - hot)=0.0; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.6 (tde-pl, tau_rest=51 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=60+-9 d (z=0.094), chi2 exp 20.1 / pl 36.3 (14 dof), 13 post-peak points over 92 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.6 (tde-pl, tau_rest=51 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=60+-9 d (z=0.094), chi2 exp 20.1 / pl 36.3 (14 dof), 13 post-peak points over 92 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.16 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2006aa z=0.093, Delta chi2=10.8 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 13 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.16; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.095" from the nucleus; nucleus = PS1 objID 164841968849539204 (extended, PSF-Kron=1.09, 85 det, 0.10" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 0.1 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=115); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gn: nuclear, SN-consistent
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.30+-0.29 (dereddened 0.07) -> T_bb=9886 K at z=0.100 (assumed 0.1); slope -27.00+-779.68 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=12.2; Delta chi2(best SN - hot)=-11.0; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=25 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=24+-2 d (z=0.000), chi2 exp 16.2 / pl 15.8 (28 dof), 29 post-peak points over 50 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=0.2 (tde-exp, tau_rest=25 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=24+-2 d (z=0.000), chi2 exp 16.2 / pl 15.8 (28 dof), 29 post-peak points over 50 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 25.9, v19-2009ip)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 33 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.15; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.006" from the nucleus; nucleus = PS1 objID 107873252931314681 (extended, PSF-Kron=0.49, 82 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.01 mag vs pre-flare baseline; W2: max excess 1.2 sigma, brightest -0.21 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=55); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015go: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 1.60); extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 3.0+-0.9 mas, scan span 70 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=-0.33+-0.14 (dereddened 0.02) -> T_bb=26410 K at z=0.100 (assumed 0.1); slope +4.48+-0.77 mag/100 d over 37 d, 3 epochs
- **N2b INCONCLUSIVE**: XP S/N=3.1; Delta chi2(best SN - hot)=0.4; blackbody best T=20000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 6 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 3.1+-1.4 mas, scan span 88 deg, 2-D=True; C10 offset 0.027" (0.9 sigma, sigma_major 0.032")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.97+-0.26 (dereddened 0.02) -> T_bb=5966 K at z=0.100 (assumed 0.1); slope -6.52+-6.63 mag/100 d over 8 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=2.5; Delta chi2(best SN - hot)=-2.1; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=0.1 (tde-exp, tau_rest=128 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=92+-11 d (z=0.000), chi2 exp 27.1 / pl 64.7 (48 dof), 48 post-peak points over 40 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.1 (tde-exp, tau_rest=128 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=92+-11 d (z=0.000), chi2 exp 27.1 / pl 64.7 (48 dof), 48 post-peak points over 40 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.06 (white): Gaia G raw SF ratio 2.20 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.06 (202/2217 pairs)
- C2 INCONCLUSIVE: shift 3.1+-1.4 mas (2.4 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 11.0, v19-2006aa)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 17 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=-0.02; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.027+-0.032" (0.9 sigma); nucleus = PS1 objID 159021467678526074 (extended, PSF-Kron=3.12, 82 det, 0.03" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.1 sigma, brightest -0.00 mag vs pre-flare baseline; W2: max excess 0.4 sigma, brightest -0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=178); 2RXS: 0 within 15"
- would settle it: colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015ha: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: C7 repeated activity; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 23 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.15+-0.12 (dereddened 0.02) -> T_bb=11584 K at z=0.100 (assumed 0.1); slope +0.44+-0.28 mag/100 d over 112 d, 3 epochs
- **N2b FAIL**: SN template preferred: XP S/N=7.8; Delta chi2(best SN - hot)=-43.0; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=56 d, T=12342 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=66+-1 d (z=0.000), chi2 exp 157.8 / pl 324.7 (86 dof), 53 post-peak points over 377 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=3.9 (tde-exp, tau_rest=56 d, T=12342 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=66+-1 d (z=0.000), chi2 exp 157.8 / pl 324.7 (86 dof), 53 post-peak points over 377 d
- **SF INCONCLUSIVE**: SF ratio 1.01 looks white but the baseline noise (9.5 uJy) is too large to detect AGN-level variability (< 0.05 x host 61.4 uJy needed): Gaia G raw SF ratio 1.76 (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (5/1087 pairs); ATLAS o SF ratio 1.01 (111/14531 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-5.2 (SALT3 x1=5.00 c=0.52); best v19-2013ej
- C4 UNAVAILABLE: timed out after 180 s
- C7 FAIL: repeated activity outside the flare: Gaia G quiet transits: 2 >5 robust-sigma highs in 2 episodes (flare peak 83 sigma); ATLAS baseline S/N>5 fraction 0.000 of 247 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.21; no Milliquas match
- C10 INCONCLUSIVE: no Pan-STARRS DR2 object within 3" (no nucleus position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 2.0 sigma, brightest -0.12 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.12 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015hc: nuclear, SN-consistent
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.1; Delta chi2(best SN - hot)=1.9; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-7.9 (tde-pl, tau_rest=10 d, T=16291 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=2+-7 d (z=0.000), chi2 exp 26.3 / pl 25.8 (32 dof), 33 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-7.9 (tde-pl, tau_rest=10 d, T=16291 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=2+-7 d (z=0.000), chi2 exp 26.3 / pl 25.8 (32 dof), 33 post-peak points over 0 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 1.60 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 19.6, v19-2013df)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 22 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.17; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.9 sigma, brightest -0.07 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.06 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlx: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.66+-0.24 (dereddened 0.01) -> T_bb=7342 K at z=0.100 (assumed 0.1); slope -7.66+-7.51 mag/100 d over 7 d, 6 epochs
- **N2b FAIL**: SN template preferred: XP S/N=22.7; Delta chi2(best SN - hot)=-37.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.0 (tde-pl, tau_rest=14 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=15+-1 d (z=0.000), chi2 exp 72.3 / pl 54.1 (57 dof), 57 post-peak points over 50 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.0 (tde-pl, tau_rest=14 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=15+-1 d (z=0.000), chi2 exp 72.3 / pl 54.1 (57 dof), 57 post-peak points over 50 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 0.90 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=4.8 (SALT3 x1=-4.92 c=-0.36); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 62 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.15; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.3 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess 0.5 sigma, brightest -0.06 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlz: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=FAIL; AGN host indicators: AllWISE W1-W2=0.97; variability: none; extras: none found
- **N0 PASS**: 29 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 4.8+-2.5 mas, scan span 90 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.89+-0.31 (dereddened 0.02) -> T_bb=6271 K at z=0.100 (assumed 0.1); slope -0.73+-0.54 mag/100 d over 145 d, 6 epochs
- **N2b FAIL**: cool blackbody: XP S/N=3.8; Delta chi2(best SN - hot)=-12.7; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2016jmc: nuclear, SN-consistent
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.6; Delta chi2(best SN - hot)=-3.5; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=4.5 (tde-exp, tau_rest=18 d, T=10000 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=17+-5 d (z=0.102), chi2 exp 15.8 / pl 18.3 (12 dof), 13 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=4.5 (tde-exp, tau_rest=18 d, T=10000 K); C3 PASS | N4b: e-fold tau_rest=17+-5 d (z=0.102), chi2 exp 15.8 / pl 18.3 (12 dof), 13 post-peak points over 0 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.08 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2006aj z=0.266, Delta chi2=72.9 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 12 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.31; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.3 sigma, brightest +0.02 mag vs pre-flare baseline; W2: max excess 0.2 sigma, brightest -0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmf: nuclear, SN-consistent
- nuclear=YES; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 YES**: C2 shift 8.2+-3.3 mas, scan span 65 deg, 2-D=True; C10 offset 0.002" (0.1 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.20+-0.17 (dereddened 0.09) -> T_bb=10873 K at z=0.100 (assumed 0.1); slope -125.91+-164.23 mag/100 d over 0 d, 3 epochs
- **N2b FAIL**: SN template preferred: XP S/N=25.1; Delta chi2(best SN - hot)=-41.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2016jmg: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares); eRASS1 X-ray source at 9.6" (eRASS1 Dec 2019-Jun 2020 = 4.0 yr after the Gaia peak: late TDE X-rays or AGN) | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b FAIL**: SN template preferred: XP S/N=16.2; Delta chi2(best SN - hot)=-200.2; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=13 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=141+-8 d (z=0.000), chi2 exp 17.0 / pl 42.6 (21 dof), 22 post-peak points over 259 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.2 (tde-pl, tau_rest=13 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=141+-8 d (z=0.000), chi2 exp 17.0 / pl 42.6 (21 dof), 22 post-peak points over 259 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 4.94 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 6428.9, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 21 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.76; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 FAIL: strong long mid-IR echo in W1,W2 (favours a nuclear flare / dusty AGN or TDE): 5 visits 0.5-3 yr after peak; W1: max excess 88.2 sigma, brightest -1.49 mag vs pre-flare baseline; W2: max excess 92.7 sigma, brightest -1.73 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 9.6" (MLFlux1=8.11387768e-14)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmh: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 13 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.27+-0.20 (dereddened 0.06) -> T_bb=10151 K at z=0.100 (assumed 0.1); slope -1.01+-2.77 mag/100 d over 15 d, 12 epochs
- **N2b FAIL**: SN template preferred: XP S/N=36.8; Delta chi2(best SN - hot)=-101.2; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=1.6 (tde-pl, tau_rest=17 d, T=15326 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=32+-2 d (z=0.000), chi2 exp 68.2 / pl 89.0 (36 dof), 33 post-peak points over 79 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=1.6 (tde-pl, tau_rest=17 d, T=15326 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=32+-2 d (z=0.000), chi2 exp 68.2 / pl 89.0 (36 dof), 33 post-peak points over 79 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 1.22 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 28.6, v19-2011ht)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 115 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.05; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess 1.1 sigma, brightest -0.14 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjg: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: eRASS1 X-ray source at 2.8" (eRASS1 Dec 2019-Jun 2020 = 2.4 yr after the Gaia peak: late TDE X-rays or AGN) | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.66+-0.21 (dereddened 0.03) -> T_bb=7314 K at z=0.100 (assumed 0.1); slope +0.30+-0.66 mag/100 d over 66 d, 2 epochs
- **N2b FAIL**: cool blackbody: XP S/N=0.0; Delta chi2(best SN - hot)=-25.3; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=6.3 (tde-pl, tau_rest=59 d, T=13496 K); C3 PASS
- **N4b INFO**: e-fold tau_rest=78+-5 d (z=0.000), chi2 exp 16.3 / pl 63.3 (13 dof), 15 post-peak points over 95 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=6.3 (tde-pl, tau_rest=59 d, T=13496 K); C3 PASS | N4b: e-fold tau_rest=78+-5 d (z=0.000), chi2 exp 16.3 / pl 63.3 (13 dof), 15 post-peak points over 95 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 0.67 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 PASS: CC: v19-2011ht z=0.400, Delta chi2=130.1 over SALT3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 32 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.19; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.2 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline
- C14 INCONCLUSIVE: AGN flag: X-ray source within 15" (eRASS1 source at 2.8" (MLFlux1=2.64390614e-13)); could also be a cluster or star (positional errors: eRASS1 ~5", 2RXS ~10-20")
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjl: nuclear, SN-consistent
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 4 Gaia G and 24 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=5.4; Delta chi2(best SN - hot)=-0.8; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-29.1 (tde-exp, tau_rest=17 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=25+-1 d (z=0.000), chi2 exp 126.3 / pl 134.8 (107 dof), 19 post-peak points over 39 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-29.1 (tde-exp, tau_rest=17 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=25+-1 d (z=0.000), chi2 exp 126.3 / pl 134.8 (107 dof), 19 post-peak points over 39 d
- **SF INCONCLUSIVE**: SF ratio 1.24 looks white but the baseline noise (13.3 uJy) is too large to detect AGN-level variability (< 0.05 x host 19.4 uJy needed): Gaia G raw SF ratio 3.19 (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (9/801 pairs); ATLAS o SF ratio 1.24 (60/4659 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=2.3 (SALT3 x1=-0.41 c=-0.04); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 49 sigma); ATLAS baseline S/N>5 fraction 0.000 of 162 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.010" from the nucleus; nucleus = PS1 objID 132032279238707930 (extended, PSF-Kron=0.88, 68 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 1.0 sigma, brightest -0.06 mag vs pre-flare baseline; W2: max excess 0.6 sigma, brightest -0.05 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=28); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjm: nuclear, SN-consistent
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=0.45+-0.08 (dereddened 0.02) -> T_bb=8108 K at z=0.031 (spec); slope +5.73+-0.68 mag/100 d over 28 d, 2 epochs
- **N2b FAIL**: SN template preferred: XP S/N=27.0; Delta chi2(best SN - hot)=-37.5; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-12.3 (tde-pl, tau_rest=19 d, T=13947 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=22+-1 d (z=0.031), chi2 exp 131.2 / pl 141.6 (136 dof), 22 post-peak points over 516 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-12.3 (tde-pl, tau_rest=19 d, T=13947 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=22+-1 d (z=0.031), chi2 exp 131.2 / pl 141.6 (136 dof), 22 post-peak points over 516 d
- **SF INCONCLUSIVE**: SF ratio 1.44 looks white but the baseline noise (39.6 uJy) is too large to detect AGN-level variability (< 0.05 x host 80.1 uJy needed): Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); ATLAS c SF ratio nan (5/390 pairs); ATLAS o SF ratio 1.44 (95/8686 pairs)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=6.3 (SALT3 x1=-3.70 c=-0.32); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 86 sigma); ATLAS baseline S/N>5 fraction 0.000 of 189 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.00; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.015" from the nucleus; nucleus = PS1 objID 182092046667869806 (extended, PSF-Kron=1.72, 70 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.7 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess 1.6 sigma, brightest -0.02 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=113); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjn: nuclear, SN-consistent
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found | position unconstrained beyond the Gaia window of the host source
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.00+-0.18 (dereddened 0.26) -> T_bb=13873 K at z=0.100 (assumed 0.1); slope -78.57+-495.48 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=2.7; Delta chi2(best SN - hot)=-3.5; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.2 (tde-pl, tau_rest=15 d, T=10004 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=22+-1 d (z=0.000), chi2 exp 2.4 / pl 2.4 (5 dof), 6 post-peak points over 30 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.2 (tde-pl, tau_rest=15 d, T=10004 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=22+-1 d (z=0.000), chi2 exp 2.4 / pl 2.4 (5 dof), 6 post-peak points over 30 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=0.9 (SALT3 x1=-5.00 c=-0.15); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 61 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.02; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.013" from the nucleus; nucleus = PS1 objID 121640400951616943 (extended, PSF-Kron=1.27, 56 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 6 visits 0.5-3 yr after peak; W1: max excess -0.9 sigma, brightest +0.03 mag vs pre-flare baseline; W2: max excess -0.2 sigma, brightest +0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=161); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ih: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 241.8+-6.4 mas, scan span 89 deg, 2-D=True; C10 offset 0.241" (7.5 sigma, sigma_major 0.032")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=1.88+-0.34 (dereddened 0.03) -> T_bb=3780 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b FAIL**: cool blackbody: XP S/N=3.9; Delta chi2(best SN - hot)=-14.2; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-2.2 (tde-exp, tau_rest=10 d, T=10001 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=10+-5 d (z=0.000), chi2 exp 136.1 / pl 136.6 (72 dof), 73 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-2.2 (tde-exp, tau_rest=10 d, T=10001 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=10+-5 d (z=0.000), chi2 exp 136.1 / pl 136.6 (72 dof), 73 post-peak points over 0 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.77 (white): Gaia G raw SF ratio 1.04 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.77 (35/797 pairs)
- C2 PASS: off-nuclear photocentre shift 242 mas at PA 254 deg (52.5 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=3.5 (SALT3 x1=-5.00 c=1.00); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 22 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.16; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.241+-0.032" (7.5 sigma); nucleus = PS1 objID 160571912873025968 (extended, PSF-Kron=0.73, 122 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.8 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 0.7 sigma, brightest -0.07 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=127); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ii: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 62.6+-4.3 mas, scan span 79 deg, 2-D=True; C10 offset 0.078" (2.4 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=13.9; Delta chi2(best SN - hot)=-15.2; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=54 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=128+-19 d (z=0.000), chi2 exp 38.4 / pl 24.8 (15 dof), 16 post-peak points over 375 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.9 (tde-pl, tau_rest=54 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=128+-19 d (z=0.000), chi2 exp 38.4 / pl 24.8 (15 dof), 16 post-peak points over 375 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.42 (white): Gaia G raw SF ratio 1.95 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.42 (112/1792 pairs)
- C2 PASS: off-nuclear photocentre shift 63 mas at PA 56 deg (15.2 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-4.2 (SALT3 x1=5.00 c=1.00); best v19-2008bo
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 18 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.40; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.078+-0.032" (2.4 sigma); nucleus = PS1 objID 138843406208140695 (extended, PSF-Kron=0.76, 78 det, 0.02" from the Gaia position)
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=90); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ij: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 67.1+-10.3 mas, scan span 81 deg, 2-D=True; C10 offset 0.068" (2.1 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.5; Delta chi2(best SN - hot)=0.0; blackbody best T=20000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=0.1 (tde-pl, tau_rest=56 d, T=14218 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=45+-6 d (z=0.000), chi2 exp 10.0 / pl 13.4 (15 dof), 16 post-peak points over 35 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.1 (tde-pl, tau_rest=56 d, T=14218 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=45+-6 d (z=0.000), chi2 exp 10.0 / pl 13.4 (15 dof), 16 post-peak points over 35 d
- **SF PASS**: max SF(>100 d)/SF(short) = 0.85 (white): Gaia G raw SF ratio 1.10 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 0.85 (58/635 pairs)
- C2 PASS: off-nuclear photocentre shift 67 mas at PA 336 deg (18.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=-0.2 (SALT3 x1=5.00 c=-0.05); best nugent-sn2n
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 19 sigma)
- C9 PASS: no AGN indicator: no AllWISE source; no Milliquas match
- C10 INCONCLUSIVE: transient-nucleus offset 0.068+-0.032" (2.1 sigma); nucleus = PS1 objID 107103542991276252 (extended, PSF-Kron=0.42, 64 det, 0.01" from the Gaia position)
- C13 INCONCLUSIVE: 4 NEOWISE-R visits: 0 pre-flare, 0 in 0.5-3 yr after peak, 2 late: no usable baseline/echo window
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=86); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2014ik: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 7 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 103.1+-9.9 mas, scan span 88 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.6; Delta chi2(best SN - hot)=-0.0; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares); radio: persistent radio source (host star formation or AGN): VLASS1=1, FIRST=1, NVSS=0
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 9.5+-2.4 mas, scan span 81 deg, 2-D=True; C10 offset 0.254" (8.0 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=17.0; Delta chi2(best SN - hot)=-4.8; blackbody best T=12500 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=0.2 (tde-pl, tau_rest=71 d, T=10123 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=97+-15 d (z=0.000), chi2 exp 51.0 / pl 17.3 (16 dof), 18 post-peak points over 525 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=0.2 (tde-pl, tau_rest=71 d, T=10123 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=97+-15 d (z=0.000), chi2 exp 51.0 / pl 17.3 (16 dof), 18 post-peak points over 525 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.16 (white): Gaia G raw SF ratio 1.81 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.16 (34/733 pairs)
- C2 INCONCLUSIVE: shift 9.5+-2.4 mas (5.6 sigma) is below the 10 mas scan-angle systematics floor: neither off-nuclear nor nuclear is claimed
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 11.0, v19-2006aa)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 24 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.63; no Milliquas match
- C10 PASS: off-nuclear: transient-nucleus offset 0.254+-0.032" (8.0 sigma); nucleus = PS1 objID 127942412894972649 (extended, PSF-Kron=1.29, 78 det, 0.24" from the Gaia position)
- C13 FAIL: strong long mid-IR echo in W1,W2 (favours a nuclear flare / dusty AGN or TDE): 4 visits 0.5-3 yr after peak; W1: max excess 21.6 sigma, brightest -0.39 mag vs pre-flare baseline; W2: max excess 19.8 sigma, brightest -0.52 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=30); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gs: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 13.6+-5.0 mas, scan span 88 deg, 2-D=True; C10 offset 0.014" (0.4 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.1; Delta chi2(best SN - hot)=-0.6; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.3 (tde-pl, tau_rest=10 d, T=49996 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=27+-7 d (z=0.000), chi2 exp 144.3 / pl 147.8 (123 dof), 54 post-peak points over 584 d
- **c INCONCLUSIVE**: N4a: Delta chi2(best SN - TDE)=-0.3 (tde-pl, tau_rest=10 d, T=49996 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=27+-7 d (z=0.000), chi2 exp 144.3 / pl 147.8 (123 dof), 54 post-peak points over 584 d
- **SF PASS**: max SF(>100 d)/SF(short) = 1.30 (white): Gaia G raw SF ratio 4.69 (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio 1.30 (158/2686 pairs); ATLAS c SF ratio nan (8/796 pairs); ATLAS o SF ratio 1.02 (132/19107 pairs)
- C2 PASS: off-nuclear photocentre shift 14 mas at PA 38 deg (11.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=2.3 (SALT3 x1=4.82 c=-0.50); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 1 >5 robust-sigma highs in 1 episodes (flare peak 16 sigma); ATLAS baseline S/N>5 fraction 0.000 of 264 nights
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.09; no Milliquas match
- C10 FAIL: nuclear (consistent with 0 within 0.05"): transient-nucleus offset 0.014+-0.032" (0.4 sigma); nucleus = PS1 objID 175581657393031237 (extended, PSF-Kron=0.54, 89 det, 0.00" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.4 sigma, brightest +0.02 mag vs pre-flare baseline; W2: max excess 1.5 sigma, brightest -0.27 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=149); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015gt: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 11.1+-4.2 mas, scan span 67 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=0.0; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- **N2a INCONCLUSIVE**: BP-RP=0.63+-0.25 (dereddened 0.11) -> T_bb=7490 K at z=0.100 (assumed 0.1); slope +14.78+-282.09 mag/100 d over 0 d, 2 epochs
- **N2b FAIL**: SN template preferred: XP S/N=14.4; Delta chi2(best SN - hot)=-103.9; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.5 sigma, brightest -0.03 mag vs pre-flare baseline; W2: max excess 0.9 sigma, brightest -0.18 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=123); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2015hb: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 64.7+-10.5 mas, scan span 88 deg, 2-D=True; C10 offset 0.055" (1.7 sigma, sigma_major 0.033")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=-0.2; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- C13 UNAVAILABLE: IRSA TAP neowiser_p1bs_psd: ConnectTimeout: HTTPSConnectionPool(host='irsa.ipac.caltech.edu', port=443): Max retries exceeded with url: /TAP/sync (Caused by ConnectTimeoutError(<HTTPSConnection(
- C14 PASS: no X-ray AGN flag: eRASS1: outside the eROSITA-DE sky (l=152); 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jlw: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 53.3+-2.1 mas, scan span 81 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: BP-RP=0.44+-0.26 (dereddened 0.16) -> T_bb=8702 K at z=0.100 (assumed 0.1); slope +239.28+-715.01 mag/100 d over 0 d, 2 epochs
- **N2b INCONCLUSIVE**: XP S/N=1.9; Delta chi2(best SN - hot)=-0.8; blackbody best T=8000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2016jma: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=FAIL e=PASS; AGN host indicators: none; variability: C7 repeated activity; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 559.7+-7.7 mas, scan span 74 deg, 2-D=True; C10 offset 0.586" (18.2 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=4.3; Delta chi2(best SN - hot)=-0.2; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2016jmi: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 8 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 28.6+-1.8 mas, scan span 64 deg, 2-D=True; C10 offset 0.047" (1.5 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=1.4; Delta chi2(best SN - hot)=0.1; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2017kjd: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=FAIL e=PASS; AGN host indicators: none; variability: stochastic baseline (SF ratio 2.30); extras: none found
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 75.5+-4.6 mas, scan span 80 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=3.12+-0.20 (dereddened 0.05) -> T_bb=3000 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=2.0; Delta chi2(best SN - hot)=-0.6; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2017kjh: off-nuclear (see sncheck)
- nuclear=OFF; a=INCONCLUSIVE b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 10.6+-2.7 mas, scan span 90 deg, 2-D=True; C10 offset 0.062" (2.0 sigma, sigma_major 0.032")
- **N2a INCONCLUSIVE**: BP-RP=0.49+-0.36 (dereddened 0.06) -> T_bb=8324 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b INCONCLUSIVE**: XP S/N=0.7; Delta chi2(best SN - hot)=-0.0; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 4 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 20.8+-3.3 mas, scan span 70 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a FAIL**: reddens (SN-like cooling): BP-RP=0.04+-0.06 (dereddened 0.07) -> T_bb=13142 K at z=0.100 (assumed 0.1); slope +3.30+-0.58 mag/100 d over 30 d, 4 epochs
- **N2b FAIL**: SN template preferred: XP S/N=54.4; Delta chi2(best SN - hot)=-337.6; blackbody best T=10000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-24.1 (tde-exp, tau_rest=23 d, T=12905 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=31+-1 d (z=0.000), chi2 exp 8.0 / pl 25.8 (13 dof), 14 post-peak points over 64 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-24.1 (tde-exp, tau_rest=23 d, T=12905 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=31+-1 d (z=0.000), chi2 exp 8.0 / pl 25.8 (13 dof), 14 post-peak points over 64 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts); Gaia G scan-angle-corrected SF ratio nan (9/502 pairs)
- C2 PASS: off-nuclear photocentre shift 21 mas at PA 355 deg (13.1 sigma, permutation p=0.002)
- C3 INCONCLUSIVE: Ia vs CC Delta chi2=3.9 (SALT3 x1=-1.37 c=-0.29); best salt3
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 48 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.08; no Milliquas match
- C10 INCONCLUSIVE: outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess -0.2 sigma, brightest +0.00 mag vs pre-flare baseline; W2: max excess -0.1 sigma, brightest +0.00 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2017kjk: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=INCONCLUSIVE d=PASS e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 PASS**: 3 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 371.4+-86.7 mas, scan span 11 deg, 2-D=False; C10 offset 0.322" (3.5 sigma, sigma_major 0.092")
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.38+-0.00 (dereddened 0.18) -> T_bb=9201 K at z=0.100 (assumed 0.1); 1 epoch(s)
- **N2b FAIL**: SN template preferred: XP S/N=16.4; Delta chi2(best SN - hot)=-131.7; blackbody best T=15000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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

### AT 2019abbc: off-nuclear (see sncheck)
- nuclear=OFF; a=FAIL b=INCONCLUSIVE c=FAIL d=PASS e=PASS; AGN host indicators: none; variability: none; extras: strong long NEOWISE mid-IR echo (common in TDEs and AGN flares)
- **N0 PASS**: 5 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 OFF**: C2 shift 29.3+-4.2 mas, scan span 89 deg, 2-D=True; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b FAIL**: SN template preferred: XP S/N=8.9; Delta chi2(best SN - hot)=-69.9; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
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
- nuclear=UNKNOWN; a=FAIL b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 FAIL**: 1 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a FAIL**: too cool for a TDE (2 sigma hot bound < 1e4 K): BP-RP=0.52+-0.00 (dereddened 0.04) -> T_bb=7697 K at z=0.041 (spec); 1 epoch(s)
- **N2b FAIL**: SN template preferred: XP S/N=17.4; Delta chi2(best SN - hot)=-202.6; blackbody best T=6000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-0.1 (tde-pl, tau_rest=10 d, T=50000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=4+-8 d (z=0.041), chi2 exp 12.2 / pl 13.9 (13 dof), 12 post-peak points over 0 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-0.1 (tde-pl, tau_rest=10 d, T=50000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=4+-8 d (z=0.041), chi2 exp 12.2 / pl 13.9 (13 dof), 12 post-peak points over 0 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio nan (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 16137.0, v19-1994i)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 6 sigma)
- C9 PASS: no AGN indicator: AllWISE W1-W2=0.03; no Milliquas match
- C10 INCONCLUSIVE: no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean position (host+flare blend) is 0.014" from the nucleus; nucleus = PS1 objID 78780717758534984 (extended, PSF-Kron=1.68, 43 det, 0.01" from the Gaia position)
- C13 PASS: no mid-IR echo: 5 visits 0.5-3 yr after peak; W1: max excess 0.4 sigma, brightest -0.01 mag vs pre-flare baseline; W2: max excess -0.3 sigma, brightest +0.01 mag vs pre-flare baseline
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

### AT 2016jmb: insufficient data
- nuclear=UNKNOWN; a=INCONCLUSIVE b=INCONCLUSIVE c=FAIL d=INCONCLUSIVE e=PASS; AGN host indicators: none; variability: none; extras: none found
- **N0 FAIL**: 2 Gaia G and 0 ATLAS flare points at S/N>5
- **N1 UNKNOWN**: C2 UNAVAILABLE; C10 INCONCLUSIVE
- **N2a INCONCLUSIVE**: no BP/RP epoch pair at S/N>3 in the flare
- **N2b INCONCLUSIVE**: XP S/N=3.8; Delta chi2(best SN - hot)=-8.2; blackbody best T=40000 K
- **N3 INCONCLUSIVE**: no peak absolute magnitude: timed out after 180 s
- **N4a INFO**: Delta chi2(best SN - TDE)=-1.7 (tde-pl, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE
- **N4b INFO**: e-fold tau_rest=2+-4 d (z=0.000), chi2 exp 296.0 / pl 295.8 (35 dof), 36 post-peak points over 220 d
- **c FAIL**: N4a: Delta chi2(best SN - TDE)=-1.7 (tde-pl, tau_rest=10 d, T=10000 K); C3 INCONCLUSIVE | N4b: e-fold tau_rest=2+-4 d (z=0.000), chi2 exp 296.0 / pl 295.8 (35 dof), 36 post-peak points over 220 d
- **SF INCONCLUSIVE**: no systematics-free baseline SF: Gaia G raw SF ratio 2.16 (not used: scan-angle systematics of extended hosts)
- C2 UNAVAILABLE: timed out after 200 s
- C3 INCONCLUSIVE: no SN template fits (best reduced chi2 34.2, salt3)
- C4 UNAVAILABLE: timed out after 180 s
- C7 PASS: quiet outside the flare: Gaia G quiet transits: 0 >5 robust-sigma highs in 0 episodes (flare peak 15 sigma)
- C9 PASS: no AGN indicator: no AllWISE source; no Milliquas match
- C10 INCONCLUSIVE: no Pan-STARRS DR2 object within 3" (no nucleus position)
- C13 INCONCLUSIVE: no usable W1/W2 photometry
- C14 PASS: no X-ray AGN flag: eRASS1: 0 within 15"; 2RXS: 0 within 15"
- would settle it: position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1" of the nucleus; colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b); peak luminosity: a spectroscopic host redshift and a better-sampled peak; light-curve shape: denser sampling of the rise and of >= 60 d of decline; baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring; classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare

