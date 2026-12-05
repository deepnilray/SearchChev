# eRASS1 x Gaia x ZTF compact-binary search (SearchChev)

Searches for new cataclysmic variables, AM CVn stars, polars and other accreting white dwarfs among eRASS1 (eROSITA-DE DR1) X-ray sources.

| Step | Script | What it does |
|---|---|---|
| 1-2 | `s1_select.py` | eRASS1 point sources with Gaia DR3 counterparts (Salvato et al. 2025 NWAY catalogue), frozen cuts in `FROZEN.md` (`common.py: F`) |
| 3 | `s3_lc.py`, `ztfbatch.py` | ZTF DR23 (dec > -30, S3 HATS parquet) and Gaia DR4 bulk epoch photometry: Lomb-Scargle 0.5-100 c/d, eclipse, flicker, outburst, high/low state |
| 3b | `s3b_raw.py` | `candidates_raw.csv` (before prior-art check) |
| 4 | `s4_prior.py` | VSX, Ritter-Kolb, Milliquas, Inight 2023/2024, Gaia DR3/DR4 vari, SIMBAD, ZVAR (`zvar/in_xray.csv`) -> `candidates_checked.csv` (NEW / KNOWN / UNVERIFIED) |
| 5 | `s5_spectra.py`, `spec.py` | DESI DR1 (Data Lab + public coadds), SDSS DR19 class; Balmer / He II emission measurement |
| validation | `validate_known.py`, `validate_periods.py`, `validate_inject.py`, `tests/` | known-CV recovery, period recovery, injection-recovery, pytest |

Workflows: `xray-validate.yml` (trigger `xray/VALIDATE`), `xray-run.yml` (trigger `xray/RUN`), `xray-final.yml` (trigger `xray/FINAL`). Results on branch `xray-results`.
Thresholds are frozen in `FROZEN.md` before the full run; `tests/test_xray.py::test_frozen_values` fails if code and FROZEN.md disagree.
