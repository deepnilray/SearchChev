# DASCH whole-sky century-scale variability search (SearchChev)

Searches Harvard plate photometry (DASCH DR7, 1880-1990) for stars with long-term trends, single dimming/brightening episodes and
large-amplitude variability, for Gaia stars with 9 <= G <= 14.5. Thresholds are frozen in `FROZEN.md` and checked by the unit tests.

Data: DASCH DR7 public web API (`api.starglass.cfa.harvard.edu/public`: `querycat`, `lightcurve`, `queryexps`; endpoints taken from the
`daschlab` source), Gaia DR4 via the ARI TAP (`gaiadr4.gaia_source`), VSX via VizieR `B/vsx/vsx`.

## Pipeline
1. `plan_coverage.py`: usable exposures per nside=4 cell (queryexps) -> `coverage_nside4.csv`; `make_order.py` -> `order.txt` (densest plate coverage first).
2. `worker.py` (GitHub Actions) takes nside=64 HEALPix pixels (~0.84 deg2, the "units"); `run_shard.py` does one pixel:
   Gaia targets and 30 arcsec neighbour context -> APASS cones (DASCH reference sources) -> proper-motion crossmatch ->
   sequential light-curve downloads (polite, exponential backoff) -> `analysis.py`.
3. `analysis.py`: standard rejections, differential plate zero points, per (series, magnitude) noise floor, per-star trend / episode /
   scatter / 1980s-vs-modern level, z-scores against the pixel's same-magnitude comparison stars, frozen candidate rule.
4. `inject.py`: injection-recovery of synthetic fades, brightenings and episodes in real light curves.
5. Output to branch `dasch-results`: `pixels/<pix>/{candidates_raw.csv, known_variables.csv, metrics.csv.gz, calibration_table.csv, field_summary.json, lc/<gaia>.csv}`,
   `tests/inject_<run>.json`. `candidates_raw.csv` is before any prior-art check; known VSX variables are kept apart as positive controls.

## Running
Edit `dasch/trigger/run.json` (`"mode": "test"` or `"full"`) and push to `dr4-engine`; `.github/workflows/dasch.yml` starts (2 runners at most).
A run stops about 20 min before the 6 h limit and a new push of the trigger file (bump `"generation"`) resumes where the results branch left off.
Unit tests: `python -m pytest dasch/tests`.

Caveats: DASCH photometry is blue-sensitive (APASS B system); Gaia G 9-14.5 reddish stars can be below the plate limit. Neighbour test uses Gaia G < 16 only.
Gaia DR4 is used for targets because the ARI archive exposes only `gaiadr4.gaia_source`.
