# Vetting of the 38 uc-white-dwarfs candidates (run 46278129623, 29-30 Nov 2026) — 4 Dec 2026

## Verdict
**11 of 38 pass every check. One of the 11 is a known ZZ Ceti star (IZ UMa) recovered at its catalogued period.
The other 10 have no published period anywhere we could check, so they are new short-period white-dwarf variable
candidates.** All 10 have periods under 1 hour (5.2 to 36.3 min). None of them has a light curve that proves an orbit
(no clean eclipses, no decisive ellipsoidal shape), so none is claimed as an ultracompact binary. The 10 are candidates,
not confirmed classes.
All 27 failures have the period in fewer than two clean light curves; of these, 12 are sampling or |f-n| aliases of
another signal, 4 sit in the CMD gap rather than on the white-dwarf sequence, and 2 are ZTF blends (some fail several).

| # | Gaia DR3 | G | P (min) | clean LCs | SIMBAD class | Reading of the light curve (candidate) |
|---|---|---|---|---|---|---|
| 1 | 231728432107379712 | 19.16 | 26.481 | 6 (4 fields, g+r, log FAP to -162) | WD? | Large (≈0.4 mag), double-humped with unequal maxima, same in g and r. Compact binary or magnetic rotator; **most interesting** |
| 2 | 3302538209462061696 | 17.07 | 29.133 | 2 (g, 2 fields) | WD* DA, = 1RXS J035315.5+095700 (X-ray) | ≈0.2 mag sinusoid; hot DA with ROSAT source |
| 3 | 2405493294227579392 | 18.04 | 34.056 | 2 (g+r) | WD* DB | ≈0.15 mag, narrow dip near phase 0.55 (possibly eclipse-like, check at 2P) |
| 4 | 2375576682347401216 | 16.89 | 36.315 | 4 (3 fields, g+r) | WD* D (LP 705-64), cool, M_G 13.3 | 0.08 mag sinusoid, g and r in phase: rotation candidate |
| 5 | 645338489994532992 | 18.81 | 31.924 | 2 (g+r) | WD* DC, cool | weak sinusoid: rotation candidate |
| 6 | 5151170778804482816 | 17.92 | 22.778 | 2 (g+r) | WD* DAH (magnetic) | 0.02-0.03 mag sinusoid: magnetic rotator candidate |
| 7 | 3598424931753893888 | 16.43 | 14.746 | 2 (g+r) | WD* DA (LP 673-41), cool, M_G 13.3 | 0.05 mag, asymmetric: rotation candidate |
| 8 | 57021123989934464 | 15.84 | 23.378 | 2 (g+r) | WD* DA | 0.02 mag; 1403 s at the long end of the ZZ Ceti range, BP-RP 0.21 at/past the red edge: ZZ Ceti or rotation |
| 9 | 5168828660668909056 | 18.29 | 5.242 | 3 (2 fields, g+r) | WD* DA | 314 s, BP-RP 0.03, M_G 11.8: inside the ZZ Ceti strip, **ZZ Ceti candidate** |
| 10 | 362222801417874816 | 16.31 | 7.873 | 3 (2 fields, g+r) | WD* DA3 (LAMOST) | 472 s, BP-RP 0.08: ZZ Ceti-range period, but DA3 suggests hotter than the strip: ZZ Ceti candidate, needs Teff |
| — | 769375702394078208 | 16.60 | 4.298 | 2 | IZ UMa, ZZA in VSX, P = 0.0029850 d | **known**; period matches VSX (positive check) |

Partial prior art (variability flagged, no period): #4 is "Periodic-other" in Arevalo et al. 2026 ZTF classification
(J/A+A/705/A247); #7 is "CV/Nova" (prob 0.86) in the same catalogue; #3 is in Mowlavi et al. 2021 Gaia DR2
large-amplitude variables (J/A+A/648/A44). All 11 carry `phot_variable_flag = VARIABLE` in Gaia DR4 (ARI TAP, matched
through `gaiadr4.dr3_neighbourhood`), so DR4 flags them as variable but our check did not look for DR4 periods.

## What was done (scripts in this folder)
1. `candidates_raw.csv`: the 38 rows with `candidate = True` from the 1,302 partition CSVs on branch `uc-results`.
2. `vet_lc.py` → `lc_checks.csv`: every ZTF DR23 light curve within 1.5" read separately (band × field × CCD quadrant),
   Lomb-Scargle 0.05-500 c/d; power and log FAP (Baluev, trials over 24-480 c/d) at f0, f0/2, 2f0; top peak in band and
   overall. **IRSA `nph_light_curves` cone queries returned "UsageFault: Internal error (invalid TAP query)" and IRSA TAP
   returned an Oracle listener error all day (ID queries worked).** The same ZTF DR23 photometry was therefore read from
   IRSA's HATS parquet copy on S3 (`followup.ztf`), which keeps each field/quadrant/band apart, as the rule needs.
3. `comb.py` → `comb.csv`: |f-n| alias test: power on the whole comb f0+n (n integer, ±3/T) in every detecting light
   curve. Plus a dominance test: if a different peak outside the 1 c/d systematics is >1.2× stronger (this catches the
   ≈47-50 c/d high-cadence sampling aliases, e.g. Gaia DR3 5090605830056251776, whose 39.3-min peak is an alias of the
   VSX 107.7-min period).
   A "clean" light curve has log FAP < -3, f0 the best member of its comb (or within 10%), f0 the top peak in 24-480 c/d,
   and is not dominated. Pass needs ≥ 2 clean light curves.
4. `vet_cat.py` → `catalogue.json`: Gaia DR3 (ESA TAP) astrometry and every neighbour within 8"; Gentile Fusillo 2021 Pwd;
   SIMBAD (CfA mirror TAP, 10"); VSX live API (30"); ALeRCE; every VizieR catalogue within 5" (mirror vizier.idia.ac.za);
   van Roestel ZTF eclipsing-WD list (`data_vanroestel_ewd.csv`); Gaia DR4 flag.
5. `assess.py` → `candidates_vetted.csv` (all 38, every column, verdict and reasons).
   Rules: no Gaia neighbour within 8" brighter than G+1; ZTF median not > 0.5 mag brighter than G; near-integer
   frequency rejected; CMD: M_G = G + 5 log10(ϖ/100), "WD sequence" if M_G ≥ 9.0 + 2.5(BP-RP) (also accepted if true
   within 1σ of parallax), "gap" if between that and 6 + 5(BP-RP), else main sequence; Pwd ≥ 0.75.
6. `cutouts.jpg` (DSS2 + PS1 colour, 40", 8" circle) and `lightcurves_folded.png` (strongest field, green title = pass).
   Image notes: #26 (2377863773908424448), #30 (3598424931753893888), #23 (3608015074033774336) and #8 (2375576682347401216)
   look offset/red in DSS2 because of proper motion (different epoch), not a blend. #5, #6, #14 and #18 have a bright star
   15-20" away, outside the 8" rule but worth a look in any follow-up of those (all four failed anyway).

## Step 2b: white-dwarf check
* All 38 have Pwd ≥ 0.768 (selection was > 0.75). No RUWE > 1.4.
* **Not on the white-dwarf sequence (CMD gap, M_G 7.5-8.4 at BP-RP -0.2 to 0)**: 498913610243369728,
  6257419870238536832, 6260329800780772608 (Pwd 0.768), 6799989928963170688. Hot subdwarf or pre-WD
  candidates; all four also failed the period tests.
* Weak parallax (ϖ/σ < 3): 641464292054953600, 309429475731319296 (ϖ/σ = 1.1), 3608015074033774336,
  381884955540495232, 6253056939379854976, 3652542030783440256 (all fail anyway).
* Spectroscopic classes: SIMBAD as in the table. The Montreal White Dwarf Database has no query API we could reach
  from a script, so MWDD was not checked separately; SIMBAD/VizieR carry the LAMOST/SDSS/DESI classes.

## Step 3: prior-art sources and what was not checked
VSX, SIMBAD, all VizieR (including Guidry et al. 2021 J/ApJ/912/125, Gaia DR3 vari tables, ASAS-SN, Chen 2020, Arevalo 2026),
ALeRCE, van Roestel eclipsing WDs: no period for any of the 10. **ZVAR not checked (needs Deepnil's login).** SCoPe: no
VizieR table found within 5", so not checked otherwise. Keller et al. 2022, Burdge ultracompact lists, AM CVn lists and
Jestin et al. 2025/26 were covered only through the all-VizieR cone (a catalogue not in VizieR would be missed); SIMBAD
otypes (no CV*, AM*) give a second check for the AM CVn and ultracompact lists.

## Failures worth knowing about
* Known objects recovered (fail on the strict two-light-curve rule but are real): 3859020040917830400 = SDSS J1035+0551
  (eclipsing WD + brown dwarf CV, VSX 82.1 min; we found the 41.0-min harmonic); 3683277061567168000 = SDSS J1240-0159
  (AM CVn, 37.4 min; our 7.38 min is not its period); 641464292054953600 = Gaia21fgn and 3608015074033774336 =
  ASASSN-19rg (AM CVn candidates in VSX, outbursting; our 4.2 and 4.9-min peaks are not trustworthy).
* Real but period ambiguous: 2377863773908424448 (G = 14.5 DA): strong signal in g and r, but 57.9 vs 60.3 vs 65.8 min
  cannot be separated from one field.
* Strong in one light curve only (need a second field before they count): 5739571574550633600 (7.82 min, r log FAP -38),
  2529337507976700928 (40.3 min, g -28), 1710719047756794368 (15.85 min, r -38, outbursting), 926663967483367808
  (24.4 min, r -20), 480736995111347712 (55.2 min, r -22).
