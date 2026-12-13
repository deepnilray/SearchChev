# dr4bulk: frozen rules (committed before the search phase)

**Version 1, 11 Dec 2026.** Everything below is fixed before the search phase. Changing any of it afterwards needs a new
`deviation_code_sha:` line with the date and the reason, and a re-run of the validation phase.

frozen_code_sha: 3e9d3de055e711b1
deviation_code_sha: 3be0c20f3e78b7ee
(Deviation 1, 12 Dec 2026, requested by Deepnil: lunar-alias cut. `alias_flag` now returns `lunar` for periods within 0.5% of
1.0351 d (the lunar-synodic alias of one day) or 29.53 d, or their harmonics P/2, P/3, 2P, 3P; `lc_cuts` rejects them like any other
alias. Reason: the DR4 real-sky search left 4 UNVERIFIED hits at P = 1.0350-1.0351 d. The cut only removes stars. Validation:
the per-source analysis is unchanged and the cut acts only on the stored period, so the validation phase is re-scored with
`score_validation.py` (which now applies the same cut) on the stored validation outputs before the search phase starts; the search
phase itself stays held by `ops/advance.py`.)
deviation_code_sha: 1a2e7801df8c050d
(Deviation 2, 12 Dec 2026, requested by Deepnil, replaces deviation 1's rule: only 1.0351 d, 0.9673 d and 29.53 d (+-0.5%) are
hard aliases (`alias_flag` label `lunar`). Their halves, thirds, doubles and triples are flagged `LUNAR_HARMONIC` in the new
`lunar` column and kept, unless the light curve's squared residuals, divided by the epoch errors, correlate with lunar illumination (Spearman >= 0.3,
p < 0.01, >= 30 epochs; Gaia times converted to MJD with +55197.0), then `lunar_harmonic`. The rule is a byte-for-byte copy
of `../lunar_alias.py`. Gaia sees no moonlight, so for this survey the hard windows only cost real stars (0.29% of log period,
0.04% of frequency, 0.02-20 d) and the harmonic test should never fire. Because the harmonic test needs the light curves,
the validation phase must be re-run, not just re-scored, before the search phase; that search stays held by `ops/advance.py`.)
(13 Dec 2026, DECISIONS.md: deviations 1 and 2 are WITHDRAWN for this channel. Gaia has no moonlight and no daily
sampling, so the lunar windows can only remove real stars here. `dr4bulk.py`, `score_validation.py` and the tests are back
to the version-1 frozen code, whose hash is `frozen_code_sha` above; the two deviation hashes no longer match any code.
That code already rejects Gaia's scanning-law aliases: the 6 h spin (4 c/d) with its harmonics and sub-harmonics, the 63 d
precession, 1 d and 1 yr (`ALIAS_BASE`). Because the code is the validated version 1, the validation run 48776739103 stands
and needs no re-run. Channel 12 uses the same detector and the same rule.)
(sha256 of `dr4bulk.py` + `events.py`, first 16 hex; `runner.py` refuses the search phase unless this hash, or a later
deviation_code_sha, matches the code.)

## Data
- Gaia DR4 bulk EpochPhotometry files (CDN `gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/`) whose HEALPix region cell reaches dec < -30
  (stars are then cut at GaiaSource dec < -30): 16027 files in `south_files.txt`, 14494 tagged `search` and 1533 tagged `validation` (sealed by sha1 of the file name). The search phase
  processes the `search` files first and the `validation` files last.
  A star whose rows run across a file boundary is completed from the neighbouring file(s) and analysed once, by the file
  that holds its first row (or by the next processed file when that one is not in the phase). Rows with non-finite
  magnitude or time, or `g_flux_over_error <= 0`, are dropped.
- GaiaSource and the Vari* period tables (`PERIOD_TABLES` in dr4bulk.py) from the same bulk release.

## Periodic search (constants in dr4bulk.py)
- Stars with MIN_EPOCHS = 40 or more G epochs. Prefilter: reduced chi2 about the median >= PREF_CHI2 = 2.5 (error floor
  ERR_FLOOR = 0.003 mag in quadrature) and amplitude >= AMP_MIN = 0.05 mag; Lomb-Scargle runs on at most the top
  PREF_TOP = 5% of the stars by chi2.
- Lomb-Scargle (nifty-ls) over FMIN = 0.05 to FMAX = 50 per day, oversampling 5.
- Candidate: FAP < FAP_MAX = 1e-10, amplitude > 0.05 mag, GMIN = 12 <= median G <= GMAX = 19, no scanning-law alias
  (1 d, 6 h, 1 yr, 63 d and harmonics, `ALIAS_BASE`), RUWE < RUWE_MAX = 1.4, no Gaia neighbour within 5 arcsec brighter than the
  candidate's G + 1 (among the GaiaSource rows of the file's own source_id range, so a neighbour in the adjacent HEALPix
  cell is not seen; known gap, kept for this version), and no period already published in the DR4 Vari* period tables.
- Rare events (events.py, every southern star with >= 15 epochs and no Gaia neighbour within 3 arcsec): single long dips,
  long irregular dimming (impact), steps of >= 0.3 mag and isolation-forest anomalies; cuts as in `search_dips`,
  `search_impact`, `search_step`, `search_anomaly`, keeping at most the top 50 dips, 50 impacts, 50 steps and 5 anomalies per file.

## Outputs
Per file under `results/<file id>/` on branch `dr4bulk-results`: `candidates_raw.csv`, `events_raw.csv`, `allstats.csv.gz` (validation phase only),
`events_lc.npz`, candidate light curves packed in `lc_candidates.tar`; all sealed with `seal.py` (age) before commit, only
`done.json` stays readable. `candidates_raw.csv` is never edited; prior-art verdicts go to a separate `*_checked.csv`.

## Validation (run 48776739103, 11 Dec 2026, 150 sealed validation files, 5.44 million southern stars with >= 40 epochs)
Known VSX periodic variables in the design range (12 <= G <= 19, >= 40 epochs, VSX period 0.02-20 d, amplitude >= 0.1 mag;
6230 stars). Recovered means passing the light-curve cuts (prefilter, FAP, amplitude, G range, alias) at the VSX
period, half or double; the RUWE, neighbour and DR4 prior-art cuts are applied only in the second row (`validation_reports/vsx/` on dr4bulk-results):

| group | n | recovered | wrong period |
|---|---|---|---|
| all | 6230 | 50.9% | 1.3% |
| RUWE < 1.4, no close neighbour | 3863 | 56.0% | 1.3% |
| eclipsing binaries | 5218 | 52.9% | 0.4% |
| RR Lyrae | 326 | 78.5% | 0.6% |
| Cepheids | 16 | 93.8% | 0 |
| delta Sct / SX Phe | 54 | 79.6% | 1.9% |
| rotational / spotted | 448 | 13.4% | 12.9% |
| period 0.2-1 d | 4085 | 70.7% | 0.4% |
| period 1-5 d | 1449 | 12.1% | 2.8% |
| period 5-20 d | 503 | 5.4% | 4.6% |

Injection-recovery on three validation files (`validation_reports/injection/`), 750-3000 injections per kind into real light curves:
- sinusoids: 94.6% recovered at the injected period (65.7% at amplitude <= 0.05 mag, 96-98% above 0.05 mag; 91-97% in every
  period bin from 0.03 to 20 d and every magnitude bin from G 12 to 19.5);
- eclipses: 67.5% at the period or a harmonic (62-70% across depth 0.1-1.0 mag);
- single dips: 27.4% (52.5% for dips longer than 30 d; dips of 5-30 d are recovered 0-2% of the time);
- steps of 0.3-1.0 mag: 100%;
- un-injected light curves (1500): no periodic candidate and no event.
Known limit, recorded before the search: periods above 1 d in real variables are recovered far less often than injected
sinusoids of the same period; these stars are mostly long-period eclipsing binaries and spotted stars.

## Launch (after the realsky run has completed with 5233/5233 tiles)
One push to dr4-engine that sets `PHASE=search` in `dr4bulk/TRIGGER` and `max-parallel: 3` for the shard job in
`.github/workflows/dr4bulk.yml`. Each run covers about 1500 files in two waves of 5.5 h (about 72 s per file); re-push TRIGGER (bump `serial`) to resume.
