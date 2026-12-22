# Where each list comes from (built 2026-12-22 by targets_build.py)

VizieR = https://vizier.cfa.harvard.edu/viz-bin/asu-tsv. Gaia = VizieR I/355/gaiadr3
(columns Source, RA_ICRS, DE_ICRS, pmRA, pmDE, Gmag, RUWE, NSS; ICRS, epoch 2016.0).
K = 2MASS Ks from VizieR II/246/out, nearest within 3" of the Gaia position at 1999.5.
known_B is empty everywhere: none of the queried target catalogues lists a field.
Random choices use seed 20261222.

## search.csv (456)
`-source=J/A+A/707/A268/wdw7 -out=GaiaDR3,RA_ICRS,DE_ICRS,Gmag`; pm from Gaia `Source=<id>`.

## templates.csv (54)
M0-M9: `-source=J/AJ/141/97/catalog SpT=<n> Kmag=8.8..11.5 WDM=0 -sort=Kmag` (West+2011);
second pass `Kmag=11.5..12.3` only where the first gave fewer than 2. Kept: Gaia match,
0<RUWE<1.4, NSS=0, no other Gaia source (G<20.7) within 15". Up to 3 per subtype.
L/T: `-source=J/AJ/161/42/table1` (Best+2021), Flag empty, no "+" in type, K<=14.3, two
brightest per subtype; position and pm from Sesame (SIMBAD); same 15" rule.
T4, T7, T8 have none that pass; T1, T5, T6 have one.

## ctrl_wdm.csv (80)
`-source=J/MNRAS/458/3808/tables1` (Rebassa-Mansergas+2016) shuffled, 2MASS Ks<14.5 (78),
topped up with 2 from `-source=J/MNRAS/402/620/table5 Kmag=<14.6` (same 2MASS cut).
Removed: within 10" of `J/A+A/506/1341/table3` (magnetic WDs) or of AM, IP, DQ entries
of `B/cb/cbdata`.

## ctrl_wd.csv (80)
`-source=J/MNRAS/527/8687/tablea1` (O'Brien+2024, 40 pc), SpType DA or DAZ, not in the 456,
not in its wide-binary table a6, not within 10" of the magnetic lists above; 14<=G<18,
sampled to the G histogram of search.csv, shortfall filled from the faintest remaining.

## pos.csv (72)
12 pilot systems of targets.json (epoch 2000 positions, matched to Gaia) plus
`-source=B/cb/cbdata` rows with any Type = AM (154), Gaia match within 3" at J2000, G<19
(90 new), the 60 brightest.
