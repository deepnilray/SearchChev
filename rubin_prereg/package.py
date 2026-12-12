"""package.py - assemble the Zenodo deposit from the build output: copies files, writes README.md and SHA256SUMS.
Usage: python package.py OUTDIR DEST"""
import hashlib, json, os, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = ["predictions_stars.csv", "predictions_events.csv", "controls.csv", "control_windows.csv", "backtest.csv",
        "calibration.json", "build_summary.json", "footprint.json"]
CODE = ["core.py", "score.py", "fetch_alerts.py", "build.py", "merge.py", "footprint.py", "package.py",
        "FROZEN.md", "REVIEW.md"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(out, dest):
    os.makedirs(dest, exist_ok=True)
    shutil.copy(os.path.join(HERE, "tests", "test_core.py"), os.path.join(dest, "test_core.py"))   # Zenodo is flat
    for f in DATA:                                   # large CSVs are deposited gzipped (gzip -9 -n)
        src = os.path.join(out, f)
        if not os.path.exists(src):
            src, f = src + ".gz", f + ".gz"
        shutil.copy(src, os.path.join(dest, f))
    for f in CODE:
        shutil.copy(os.path.join(HERE, f), os.path.join(dest, f))
    s = json.load(open(os.path.join(out, "build_summary.json")))
    cal = json.load(open(os.path.join(out, "calibration.json")))
    fp = json.load(open(os.path.join(out, "footprint.json")))
    cls = ", ".join(f"{k} {v}" for k, v in sorted(s["qualified_by_class"].items()))
    calt = ", ".join(f"{k} {v:.2f}" for k, v in sorted(cal["calibration_factor"].items()))
    readme = f"""# Pre-registration: how completely do Rubin's public alerts catch known periodic variables?

Author: Deepnil Ray (ORCID 0000-0001-8779-0700). Built 2026-12-12 on GitHub Actions
(https://github.com/deepnilray/SearchChev, branch rubin-prereg). No Rubin alert for any listed star was looked at
before this deposit. The rules are in FROZEN.md; the scoring code is score.py with core.py.

## What is predicted
{s['events']:,} predicted brightness events of {s['stars']:,} known periodic variables (eclipses, RR Lyrae maxima,
long-period and other extremes) in 80 sky tiles of the Rubin survey area (RA 30-150 deg, Dec -25 to +5 deg) between
2026-12-20 and 2027-02-18 UTC, from Fourier fits to ZTF DR23 light curves. {s['eligible_stars']:,} stars pass the
period-stability and fold-quality cut; {s['qualified_events']:,} events of {s['stars_with_qualified_event']:,} stars are
qualified (timing sigma <= a quarter of the event duration, |delta m| >= 0.10 mag): {cls}. {s['searchchev_stars']} stars come from the
SearchChev catalogue (doi 10.5281/zenodo.24867256). Control list: {s['controls']:,} constant stars, scored in
{s['control_windows']:,} windows transplanted from paired variables. Timing calibration factors from a back-test on
ZTF data alone: {calt} (LPV and PER have too few eligible tests and take the largest factor). Footprint from ALeRCE LSST aggregates: {'used' if any(s['footprint_used']) else 'not used'}
({fp.get('status')}).

## Files
- predictions_stars.csv: one row per variable: Gaia DR4 source_id, position, proper motion, class, period P (d),
  tref_hmjd, Fourier coefficients coef_r / coef_g (magnitude = c0 + sum_k a_k cos(2 pi k (t - tref)/P)
  + b_k sin(...), t in ZTF HMJD; core.predict_mag gives the magnitude at a Rubin MJD TAI), ZTF object id.
- predictions_events.csv.gz (gzip): one row per event: event_id, star_id, kind (faint / bright), centre t_center_tai and
  window t_lo_tai..t_hi_tai (geocentric MJD TAI), calibrated sigma_t_d, duration_d, predicted dm_r,
  expected_sign of the difference flux, qualified.
- controls.csv, control_windows.csv.gz: constant stars and the windows they are scored in.
- backtest.csv, calibration.json: the timing back-test and the per-class factors.
- build_summary.json, footprint.json: counts, tiles, and the alert-footprint aggregate used to pick tiles.
- Code: core.py and score.py (frozen), fetch_alerts.py (scoring-time adapter), build.py, merge.py,
  footprint.py, package.py, test_core.py (pytest). REVIEW.md: independent error review and fixes.
- SHA256SUMS: hashes of every file above.

## Scoring
Uncompress any .csv.gz file first (gunzip -k). After 2027-02-18: python fetch_alerts.py . CACHE; python fetch_alerts.py . CACHE --merge; python score.py . CACHE RESULTS.
Primary result: C_observed excluding LPV, with a Wilson 95 % interval, against the control chance-catch rate.
"""
    open(os.path.join(dest, "README.md"), "w").write(readme)
    files = sorted(os.path.relpath(os.path.join(r, f), dest) for r, _, fs in os.walk(dest) for f in fs
                   if f != "SHA256SUMS")
    open(os.path.join(dest, "SHA256SUMS"), "w").write("".join(f"{sha(os.path.join(dest, f))}  {f}\n" for f in files))
    print(open(os.path.join(dest, "SHA256SUMS")).read())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
