# century/: stars that changed brightness over a century (DASCH vs Gaia)

Plan and gate: PLAN.md. Code review: REVIEW.md. Frozen all-sky rules (before Phase 3): FROZEN.md.

- `samples.py` builds the Phase 1 target lists from VizieR (KIC, Tycho-2 spectral types).
- `fetch.py` pulls Gaia DR3 fields and DASCH DR7 light curves, reusing `dasch/dasch_api.py` and `dasch/analysis.py`
  (imported, never edited).
- `model.py` does the systematics model, scoring, false-alarm calibration and injection-recovery (no network).
- Runs on GitHub Actions only (`.github/workflows/century.yml`), triggered by a push to branch `century` that changes
  `trigger/run.json` (`mode`: `probe` or `phase1`). At most 2 runners. Results go to branch `century-results`;
  per-star tables are sealed with `seal.py` first.
