"""SearchChev channel 21: one-off extragalactic transients (supernovae first) in Gaia DR4 epoch photometry that the
Gaia Science Alerts never announced.  One work unit = one EpochPhotometry bulk file, all sky.
  python archsn.py FILE OUTDIR [--pilot]          (FILE as listed in ../dr4bulk/epoch_files.txt)
Two detectors run on every light curve (G band, days):
  flare  : a long-lived source (span > 730 d) that is quiet except for one bright episode lasting <= 300 d
           (a supernova blended with its host galaxy, or a nuclear flare)
  orphan : a source that exists for <= 730 d and fades after its brightest point (a supernova Gaia catalogued on its own)
Outputs (OUTDIR): candidates.csv (sealed by the runner) and done.json (counts and gate statistics only, public).
The constants below are frozen before the search (see FROZEN.md); every change after that is logged as a deviation."""
import os, sys, json, time, argparse, hashlib, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "dr4bulk"))
import dr4bulk as B                     # bulk-file access, row-group reader, boundary-star completion, GaiaSource rows

# ------------------------------------------------------------------ frozen detector constants
ERR_FLOOR = 0.01        # mag, added in quadrature to the photon error
MIN_N = 6               # epochs a light curve needs before either detector looks at it
FL_MIN_SPAN = 730.0     # flare: source must be seen over more than this many days
FL_DMAG = 0.30          # flare: points must be at least this much brighter than the baseline ...
FL_NSIG = 5.0           # ... and this many baseline scatters, and this many photon errors
FL_MIN_PTS = 3          # flare: bright points needed
FL_MIN_DAYS = 2         # flare: bright points in at least this many separate visits (asteroids and glitches hit one)
FL_MAX_WIN = 300.0      # flare: all bright points within this many days
FL_PRE, FL_POST = 30.0, 150.0   # flare: baseline excludes this many days before / after the bright window (rise, tail)
FL_MIN_BASE = 10        # flare: baseline points needed outside the window
FL_BASE_BAD = 0.05      # flare: at most this fraction of baseline points may be brighter than baseline - 3 sigma
OR_MAX_SPAN = 730.0     # orphan: source seen over at most this many days
OR_MIN_DAYS = 3         # orphan: detections in at least this many separate visits
OR_AMP = 0.50           # orphan: fades by at least this much after its brightest point
OR_MIN_AFTER = 3        # orphan: points after the peak
OR_CORR = 0.60          # orphan: correlation of magnitude with time after the peak (fading)
B_MIN = 15.0            # |b| >= this (Galactic plane excluded)
LMC = (80.894, -69.756, 8.0); SMC = (13.187, -72.829, 4.0)   # ra, dec, radius (deg) excluded
G_MAX = 20.7            # median G of the light curve

def code_sha():
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16]

def n_visits(t, gap=1.0):
    """Separate visits among sorted times: a new visit starts after a gap of more than `gap` days (Gaia's two fields of
    view see a source ~106 min apart, which is one visit)."""
    return 0 if len(t) == 0 else 1 + int(np.sum(np.diff(np.sort(t)) > gap))

def robust(m):
    med = float(np.median(m)); mad = float(np.median(np.abs(m - med)))
    return med, max(1.4826 * mad, 0.02)

def detect(t, m, e):
    """t days (sorted), m mag, e mag error.  Returns a dict for a detection, else None."""
    n = len(t)
    if n < MIN_N: return None
    span = t[-1] - t[0]
    if span > FL_MIN_SPAN:
        base, sig = robust(m)
        thr = max(FL_DMAG, FL_NSIG * sig)
        br = (m < base - thr) & ((base - m) > FL_NSIG * e)
        if br.sum() < FL_MIN_PTS: return None
        tb = t[br]
        if tb[-1] - tb[0] > FL_MAX_WIN: return None
        if n_visits(tb) < FL_MIN_DAYS: return None
        out = (t < tb[0] - FL_PRE) | (t > tb[-1] + FL_POST)
        if out.sum() < FL_MIN_BASE: return None
        base2, sig2 = robust(m[out])
        if np.mean(m[out] < base2 - 3 * sig2) > FL_BASE_BAD: return None
        if np.any(br & out): return None
        k = int(np.argmin(np.where(br, m, np.inf)))
        return dict(kind="flare", n=n, span=round(span, 1), base=round(base2, 3), sig=round(sig2, 3),
                    peak_mag=round(float(m[k]), 3), dmag=round(base2 - float(m[k]), 3), t_peak=round(float(t[k]), 2),
                    win0=round(float(tb[0]), 2), win1=round(float(tb[-1]), 2), n_bright=int(br.sum()),
                    n_before=int((t < tb[0] - FL_PRE).sum()), n_after=int((t > tb[-1] + FL_POST).sum()))
    if span <= OR_MAX_SPAN:
        if n_visits(t) < OR_MIN_DAYS: return None
        k = int(np.argmin(m)); after = t > t[k]
        if after.sum() < OR_MIN_AFTER: return None
        ta, ma = t[after], m[after]
        amp = float(ma.max() - m[k])
        if amp < OR_AMP or np.std(ta) == 0 or np.std(ma) == 0: return None
        c = float(np.corrcoef(ta, ma)[0, 1])
        if not np.isfinite(c) or c < OR_CORR: return None
        slope = float(np.polyfit(ta, ma, 1)[0])
        if slope <= 0: return None
        return dict(kind="orphan", n=n, span=round(span, 1), peak_mag=round(float(m[k]), 3), t_peak=round(float(t[k]), 2),
                    dmag=round(amp, 3), fade_corr=round(c, 3), fade_slope=round(slope, 5), n_before=int((t < t[k]).sum()),
                    n_after=int(after.sum()), win0=round(float(t[0]), 2), win1=round(float(t[-1]), 2))
    return None

# ------------------------------------------------------------------ injection-recovery and controls (gate statistics)
def sn_shape(dt):
    """Normalised flux of a generic supernova, peak 1 at dt = 0 (days).  Rise ~15 d, then two-stage decline."""
    dt = np.asarray(dt, float)
    return np.where(dt < 0, np.exp(-0.5 * (dt / 15.0) ** 2) * (dt > -60),
                    0.6 * np.exp(-dt / 25.0) + 0.4 * np.exp(-dt / 80.0))

def inject(t, m, e, rng):
    """Add a supernova at a random time inside the light curve; returns new mags and the true peak contrast (mag)."""
    t0 = rng.uniform(t[0] + 30, t[-1] - 30)
    dpk = rng.uniform(0.1, 2.5)                       # peak brightening of host + SN over the host, mag
    r = 10 ** (0.4 * dpk) - 1                         # SN peak flux / host flux
    f = 10 ** (-0.4 * m) * (1 + r * sn_shape(t - t0))
    sigf = f * e / 1.0857
    f = f + rng.normal(0, 1, len(t)) * sigf * np.sqrt(np.clip(r * sn_shape(t - t0), 0, None))   # extra SN photon noise
    covered = int(((t >= t0 - 15) & (t <= t0 + 60)).sum())
    return -2.5 * np.log10(np.clip(f, 1e-30, None)), dpk, t0, covered

def gal_lat_ok(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra=np.asarray(ra) * u.deg, dec=np.asarray(dec) * u.deg)
    ok = np.abs(c.galactic.b.deg) >= B_MIN
    for r0, d0, rad in (LMC, SMC):
        ok &= c.separation(SkyCoord(r0 * u.deg, d0 * u.deg)).deg > rad
    return ok

# ------------------------------------------------------------------ one bulk file
def process(fn, outdir, pilot=False, alerts=None, seed=0):
    """alerts: DataFrame source_id, name, cls (Gaia alerts in DR4, with their published class) or None."""
    t0 = time.time(); os.makedirs(outdir, exist_ok=True)
    st = {"file": fn, "pilot": pilot, "code_sha": code_sha()}
    ep = B.read_rowgroups("Photometry/EpochPhotometry/" + fn, B.EP_COLS)
    st["epoch_rows"] = len(ep)
    ep = B.complete_boundaries(fn, ep, st)
    ep = ep[np.isfinite(ep.g_mag) & np.isfinite(ep.g_flux_over_error) & (ep.g_flux_over_error > 0) & np.isfinite(ep.g_obs_time)]
    ep = ep.sort_values(["source_id", "g_obs_time"], kind="mergesort")
    if not len(ep):
        st.update(n_sources=0, seconds=round(time.time() - t0)); json.dump(st, open(os.path.join(outdir, "done.json"), "w"), indent=1)
        pd.DataFrame().to_csv(os.path.join(outdir, "candidates.csv"), index=False); return st
    sid = ep.source_id.values
    gs = B.table_rows("GaiaSource", int(sid.min()), int(sid.max()), B.GS_COLS, "").drop_duplicates("source_id").set_index("source_id")
    cuts = np.flatnonzero(np.diff(sid)) + 1; starts = np.r_[0, cuts]; ends = np.r_[cuts, len(sid)]
    us = sid[starts]
    ra = gs.ra.reindex(us).values; dec = gs.dec.reindex(us).values
    have = np.isfinite(ra) & np.isfinite(dec)
    sky = np.zeros(len(us), bool); sky[have] = gal_lat_ok(ra[have], dec[have])
    tt = ep.g_obs_time.values.astype(float); mm = ep.g_mag.values.astype(float)
    ee = np.hypot(1.0857 / ep.g_flux_over_error.values.astype(float), ERR_FLOOR)
    alert_ids = set(alerts.source_id) if alerts is not None else set()
    sn_ids = set(alerts.source_id[alerts.cls.str.contains("SN", na=False)]) if alerts is not None else set()
    rng = np.random.default_rng(seed + (int(us[0]) % 100000))
    rows, n_elig, n_flare_elig, n_star_elig, n_star_det = [], 0, 0, 0, 0
    sn_seen, sn_hit, sh_n, sh_det = [], [], 0, 0
    inj = []
    for k, (s, en) in enumerate(zip(starts, ends)):
        if not sky[k] or en - s < MIN_N: continue
        t = tt[s:en]; m = mm[s:en]; e = ee[s:en]
        if np.median(m) > G_MAX: continue
        n_elig += 1
        d = detect(t, m, e)
        sidk = int(us[k])
        pg = float(gs.classprob_dsc_combmod_galaxy.get(sidk, np.nan)); pq_ = float(gs.classprob_dsc_combmod_quasar.get(sidk, np.nan))
        is_star = np.isfinite(pg) and pg < 0.1 and (not np.isfinite(pq_) or pq_ < 0.1)
        long_ = t[-1] - t[0] > FL_MIN_SPAN and len(t) >= 20
        if long_: n_flare_elig += 1
        if is_star: n_star_elig += 1; n_star_det += d is not None
        if sidk in sn_ids: sn_seen.append(sidk); sn_hit.append(d is not None)
        if d is not None:
            d.update(source_id=sidk, ra=float(ra[k]), dec=float(dec[k]), gaia_alert=sidk in alert_ids,
                     p_galaxy=pg, p_quasar=pq_, g_mean=float(gs.phot_g_mean_mag.get(sidk, np.nan)),
                     var_flag=str(gs.phot_variable_flag.get(sidk, "")), ruwe=float(gs.ruwe.get(sidk, np.nan)))
            rows.append(d)
        if pilot and long_:
            if rng.random() < 0.2:                       # shuffled-time control on a random fifth of long light curves
                sh_n += 1; sh_det += detect(t, rng.permutation(m), e) is not None
            if d is None and rng.random() < 0.2:         # injection into quiet long light curves (hosts and stars alike)
                mi, dpk, ti, cov = inject(t, m, e, rng)
                r = detect(t, mi, e)
                ok = r is not None and r["kind"] == "flare" and abs(r["t_peak"] - ti) < 60
                inj.append((round(dpk, 3), cov, int(ok), int(np.isfinite(pg) and pg > 0.5)))
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(outdir, "candidates.csv"), index=False)
    st.update(n_sources=int(len(us)), n_eligible=n_elig, n_long=n_flare_elig, n_det=int(len(C)),
              n_flare=int((C.kind == "flare").sum()) if len(C) else 0, n_orphan=int((C.kind == "orphan").sum()) if len(C) else 0,
              n_det_alerted=int(C.gaia_alert.sum()) if len(C) else 0,
              n_star_eligible=n_star_elig, n_star_det=int(n_star_det),
              sn_alerts_seen=len(sn_seen), sn_alerts_recovered=int(sum(sn_hit)),
              shuffled_n=sh_n, shuffled_det=int(sh_det), seconds=round(time.time() - t0))
    if pilot and inj:
        I = pd.DataFrame(inj, columns=["dpk", "covered", "rec", "host_gal"])
        st["inj"] = I.to_dict(orient="list")             # aggregate-only: contrast, coverage, recovered flag
    json.dump(st, open(os.path.join(outdir, "done.json"), "w"), indent=1, default=float)
    return st

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("file"); ap.add_argument("outdir"); ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--alerts", default=None); a = ap.parse_args()
    al = pd.read_csv(a.alerts) if a.alerts else None
    print(json.dumps(process(a.file, a.outdir, a.pilot, al), default=float)[:2000])
