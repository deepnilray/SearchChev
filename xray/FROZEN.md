# Frozen selection thresholds (committed before the full run)

Catalogue: Salvato et al. 2025 eRASS1 (eROSITA-DE DR1) Gaia DR3 counterpart catalogue, which carries the Main-catalogue columns for every
point-like source plus the NWAY counterpart probabilities (https://erosita.mpe.mpg.de/dr1/). Western Galactic hemisphere (l >= 180) only.

Base sample: `clean` and `bestCTP`, NWAY_match_flag = 1, DET_LIKE_0 >= DET_LIKE_MIN, NWAY_p_any >= P_ANY_MIN, NWAY_p_i >= P_I_MIN, no FLAG_OPT.
AGN / galaxy / QSO veto (AGN, exgal, HECATE, zspec, GDR3_PQSO >= PQSO_MAX, GDR3_PGal >= PGAL_MAX) is waived when parallax S/N >= STAR_PLX_SNR and G <= STAR_G_MAX.

Criteria (any one selects): W = M_G more than BELOW_MS_MIN mag fainter than the main-sequence locus at the same BP-RP (M_G <= MG_MAX);
X = log10(Fx/Fopt) >= FXFO_MIN and L_X >= LX_MIN (needs parallax S/N >= PLX_SNR_MIN); B = no good parallax, proper-motion S/N >= PM_SNR_MIN, BP-RP <= BLUE_BPRP, G <= NOPLX_G_MAX.
Main-sequence locus: M_G = 3.9 + 4.2 (BP-RP - 0.5), BP-RP clipped to [0.3, 2.8]. log10(Fx/Fopt) = log10(F_X[0.2-2.3 keV]) + G/2.5 + 5.37.

Light-curve flags: periodic = Lomb-Scargle 0.5-100 c/d (DR4: 0.5-50), Baluev FAP < 1e-8 (DR4: 1e-10), power >= 0.2 (DR4: 0.3), 5-95% amplitude > 0.05 mag, n >= 50, not a 1-day alias;
outburst = >= 3 points more than 1 mag above the median and 1st-percentile brightening > 1 mag; high_low_state = >= 30 nights, 10-90% nightly range > 1 mag and bimodality coefficient > 0.6;
eclipse = periodic and folded dip > max(0.3 mag, 5 x median error) in <= 5 of 25 phase bins; flicker = short-timescale (<0.03 d) scatter ratio > 1.8.
Raw candidate = any light-curve flag, or criteria W and X together. Verdict: KNOWN if any prior-art hit (catalogue cone 3", SIMBAD 5", Gaia DR4 variability table, ZVAR period match), UNVERIFIED if a service failed and nothing was found, else NEW.

## Deviations

- 12 Dec 2026 (requested by Deepnil): lunar-alias cut. `common.is_alias` now also flags frequencies whose period is within 0.5% of
  1.0351 d (lunar-synodic alias of one day) or 29.53 d, or their harmonics P/2, P/3, 2P, 3P, so such stars lose the periodic flag.
  Reason: 4 UNVERIFIED hits of the DR4 real-sky search sat at P near 1.035 d. The cut only removes candidates. The full run had not
  started when this was made, so no results are affected.
- 12 Dec 2026 (requested by Deepnil), deviation 2, replaces the rule above: only 1.0351 d, 0.9673 d and 29.53 d (within 0.5%)
  are hard aliases. Their halves, thirds, doubles and triples are flagged LUNAR_HARMONIC (`lunar` metric) and keep the
  periodic flag, unless the squared residuals divided by the errors correlate with lunar illumination (Spearman at least 0.3, p below 0.01, at
  least 30 points), then they count as aliases. Rule in `../lunar_alias.py`. The full run has still not started.

## Constants (parsed by the test-suite)

DET_LIKE_MIN = 8.0
P_ANY_MIN = 0.3
P_I_MIN = 0.5
PQSO_MAX = 0.5
PGAL_MAX = 0.5
PLX_SNR_MIN = 3.0
PM_SNR_MIN = 5.0
BELOW_MS_MIN = 1.0
MG_MAX = 14.5
FXFO_MIN = -0.5
LX_MIN = 3e+30
BLUE_BPRP = 0.45
NOPLX_G_MAX = 21.0
STAR_PLX_SNR = 5.0
STAR_G_MAX = 20.0
