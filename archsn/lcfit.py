"""SearchChev channel 21, proof step, evidence 3 (PROOF_PLAN.md, label PHOT-CLASS): photometric classification from
the Gaia DR4 epoch light curves in G, BP and RP.

For each source the transient light curve is the epoch flux (e-/s) minus the host level (median of the quiet transits
outside [nondet - 30 d, peak + 400 d]; zero for Gaia-alerted controls, whose Gaia source is the supernova itself).
Supernova models are fitted with sncosmo through the Gaia passbands (gaia::g, gaia::gbp, gaia::grp, Vega system with
the Gaia DR3 photometric zero points): Ia = SALT3 (x1, c free within normal ranges), Ibc / IIP / IIL / IIn = Nugent
templates.  Redshift is fixed at the host value when known, otherwise free in [0.01, 0.5].  Reported per type: chi^2,
fitted t0 and z.  Type family claimed only with Delta chi^2 >= 25 (II family = best of IIP, IIL, IIn), scored first on
the controls exactly as for the spectra.

usage: python lcfit.py fit_targets.csv target_files.csv OUTDIR
"""
import os, sys, time, bisect, traceback, warnings
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dr4bulk"))
import dr4bulk as B
warnings.filterwarnings("ignore")

ZP = {"g": 25.6874, "bp": 25.3385, "rp": 24.7479}           # Gaia DR3 Vega zero points (e-/s)
BAND = {"g": "gaia::g", "bp": "gaia::gbp", "rp": "gaia::grp"}
MODELS = {"Ia": "salt3", "Ibc": "nugent-sn1bc", "IIP": "nugent-sn2p", "IIL": "nugent-sn2l", "IIn": "nugent-sn2n"}

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

_files = None
def file_for(sid):
    """EpochPhotometry bulk file holding source_id sid (files are in source_id order): bisect on row-group ranges."""
    global _files
    if _files is None:
        _files = [l.split("\t")[0].strip().lstrip("./") for l in open(os.path.join(B.HERE, "epoch_files.txt")) if l.strip()]
    lo, hi = 0, len(_files) - 1; sid = int(sid)
    while lo <= hi:
        mid = (lo + hi) // 2; f = _files[mid]; rg = B.footer("Photometry/EpochPhotometry/" + f)
        a, b = rg[0][0], rg[-1][1]
        if sid < a: hi = mid - 1
        elif sid > b: lo = mid + 1
        else: return f
    return None

COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_obs_time", "bp_flux", "bp_flux_error",
        "rp_obs_time", "rp_flux", "rp_flux_error"]

def light_curve(sid, fname):
    path = "Photometry/EpochPhotometry/" + (fname if "/" in fname else _full(fname))
    rgs = [k for k, (a, b) in enumerate(B.footer(path)) if a <= int(sid) <= b]
    d = B.read_rowgroups(path, COLS, rgs); d = d[d.source_id == int(sid)]
    out = []
    for b in ("g", "bp", "rp"):
        t, f, e = d[f"{b}_obs_time"], d[f"{b}_flux"], d[f"{b}_flux_error"]
        ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        out.append(pd.DataFrame(dict(mjd=t[ok] + 55197.0, flux=f[ok], err=e[ok], band=b)))
    return pd.concat(out, ignore_index=True)

def _full(short):
    global _files
    if _files is None: file_for(0)
    return next(f for f in _files if f.endswith(f"EpochPhotometry_{short}.parquet"))

def fit_source(row, lc):
    import sncosmo
    from astropy.table import Table
    t0g, tnd = float(row.mjd_peak), float(row.mjd_nondet)
    control = str(row.role).startswith("control")
    quiet = (lc.mjd < tnd - 30) | (lc.mjd > t0g + 400)
    host = {b: (0.0 if control else float(np.median(lc.flux[quiet & (lc.band == b)]))) for b in ("g", "bp", "rp")}
    if not control and min((quiet & (lc.band == b)).sum() for b in ("g", "bp", "rp")) < 5:
        return [dict(source_id=row.source_id, note="fewer than 5 quiet transits in a band")]
    win = (lc.mjd >= tnd - 30) & (lc.mjd <= t0g + 200)
    w = lc[win].copy(); w["flux"] = w.flux - w.band.map(host)
    if len(w) < 6: return [dict(source_id=row.source_id, note=f"only {len(w)} points in the window")]
    # host scatter adds to the errors: quiet-transit RMS about the median, per band
    for b in ("g", "bp", "rp"):
        q = lc.flux[quiet & (lc.band == b)]
        extra = float(np.std(q - np.median(q))) if (not control and len(q) > 5) else 0.0
        m = w.band == b; w.loc[m, "err"] = np.hypot(w.err[m], extra)
    data = Table(dict(time=w.mjd.values, band=w.band.map(BAND).values, flux=w.flux.values, fluxerr=w.err.values,
                      zp=w.band.map(ZP).values, zpsys=["vega"] * len(w)))
    zfix = pd.notna(row.z) and float(row.z) > 0
    res = []
    for T, name in MODELS.items():
        try:
            model = sncosmo.Model(source=name)
            pars = ["t0", "amplitude"] if name != "salt3" else ["t0", "x0", "x1", "c"]
            nug = name.startswith("nugent")                # Nugent phase 0 = explosion (B peak 11-17 d later): t0 precedes the Gaia peak
            bounds = {"t0": (t0g - 70, t0g + 20) if nug else (t0g - 40, t0g + 40)}
            starts = (-45, -25, -5) if nug else (-15, 0, 15)
            if name == "salt3": bounds.update(x1=(-3, 3), c=(-0.3, 0.5))
            if zfix: model.set(z=float(row.z))
            else: pars = ["z"] + pars; bounds["z"] = (0.01, 0.5)
            model.set(t0=t0g)
            best = None
            for dt in starts:                      # a few t0 starts against local minima
                model.set(t0=t0g + dt)
                try:
                    r, fm = sncosmo.fit_lc(data, model, pars, bounds=bounds, modelcov=False)
                    if best is None or r.chisq < best[0].chisq: best = (r, fm)
                except Exception: continue
            if best is None: res.append(dict(source_id=row.source_id, type=T, note="fit failed")); continue
            r, fm = best
            res.append(dict(source_id=row.source_id, type=T, chi2=float(r.chisq), ndof=int(r.ndof),
                            t0=float(fm.get("t0")), z=float(fm.get("z")), n_points=len(w)))
        except Exception as e:
            res.append(dict(source_id=row.source_id, type=T, note=f"{type(e).__name__}: {str(e)[:120]}"))
    # Gaia epoch errors underestimate the scatter of a fading point source on a galaxy: rescale every chi^2 by the
    # best fit's reduced chi^2 (when > 1) so Delta chi^2 >= 25 is not met by error underestimation alone
    ok = [r for r in res if "chi2" in r and r["ndof"] >= 1]
    if ok:
        b = min(ok, key=lambda r: r["chi2"]); s2 = max(1.0, b["chi2"] / b["ndof"])
        for r in ok: r["chi2_raw"] = r["chi2"]; r["chi2"] = r["chi2"] / s2; r["err_scale2"] = s2
    return res

def main():
    T = pd.read_csv(sys.argv[1], dtype={"source_id": str}); F = pd.read_csv(sys.argv[2], dtype={"source_id": str})
    fmap = dict(zip(F.source_id, F.file)); out = sys.argv[3]; os.makedirs(out, exist_ok=True)
    rows = []
    for r in T.itertuples():
        t = time.time()
        try:
            fn = fmap.get(r.source_id) or file_for(r.source_id)
            if fn is None: got = [dict(source_id=r.source_id, note="no epoch photometry file")]
            else: got = fit_source(r, light_curve(r.source_id, fn))
        except Exception as e:
            got = [dict(source_id=r.source_id, note=f"ERROR {type(e).__name__}: {str(e)[:150]}")]; traceback.print_exc()
        for g in got: g.update(tns_name=r.tns_name, role=r.role)
        rows += got
        log(r.tns_name, r.role, f"{time.time()-t:.0f}s", "(sealed)" if r.role == "target" else
            [(g.get("type"), round(g.get("chi2", np.nan), 1)) for g in got], got[0].get("note", ""))
        pd.DataFrame(rows).to_csv(os.path.join(out, "fits.csv"), index=False)
    log("DONE", len(T))

if __name__ == "__main__":
    main()
