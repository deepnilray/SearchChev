"""SearchChev channel 21, proof step (PROOF_PLAN.md): classify transients from Gaia DR4 epoch BP/RP spectra.

Model for one source, forward-modelled through the Gaia instrument with GaiaXPy 3.0 (no hand calibration):
    observed samples of transit e = M_e (s_e * c_host + a_e * c_T(phase_e; z))
M_e = a_ij @ design (GaiaXPy), c_host = host coefficients (BP+RP) fitted on quiet transits, s_e = per-transit host
scale (absorbs scan-angle effects of extended galaxies), c_T = DR4 coefficients simulated by GaiaXPy from a supernova
template SED of type T at the host redshift and the transit's rest-frame phase, a_e >= 0 = transient amplitude.
For every type T the fit is run over a grid of peak-time offsets (and redshifts when the host has none); the best
chi^2 per type is kept.  Detection S/N = sqrt(chi2_null - chi2_best).  Decision rule (frozen in PROOF_PLAN.md):
a type is claimed only if S/N passes the threshold set by the injection gate and Delta chi^2 >= 25 to every other type.

usage: python xpfit.py TARGETS.csv XPDIR CALIB.h5 OUTDIR
TARGETS.csv: source_id, tns_name, role, mjd_nondet, mjd_peak, z (z may be empty).
XPDIR/<source_id>.* : DataLink epoch-spectrum files; if none, GaiaXPy fetches the source from the Gaia archive.
Output: OUTDIR/fits.csv (one row per source and type), OUTDIR/<source_id>.npz (per-transit amplitudes, residuals).
"""
import os, sys, io, glob, json, time, traceback
import numpy as np, pandas as pd

TYPES = {"Ia": "hsiao", "Ibc": "nugent-sn1bc", "IIP": "nugent-sn2p", "IIL": "nugent-sn2l", "IIn": "nugent-sn2n",
         "hot": None}                      # hot: 15 000 K blackbody, stands in for nuclear (AGN / TDE) flares
PHASE_WIN = (-15.0, 80.0)                  # rest-frame days around peak used for every type alike
DT_GRID = np.arange(-20.0, 20.1, 5.0)      # trial offsets of the true peak from the Gaia light-curve peak
Z_GRID = np.round(np.arange(0.02, 0.41, 0.03), 3)
WAVE = np.arange(330.0, 1050.0, 2.0)       # nm, simulator input grid
OBMT_OFFSET = 1396.8443                    # Gaia time [d] = OBMT[ns]/86400e9 + offset (fitted on DR4 epoch photometry,
                                           # residual < 0.006 d)

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def transit_mjd(tid):
    from gaiaxpy.xp_epoch_spectra.satellite import obmt
    return obmt(int(tid)) / 86400e9 + OBMT_OFFSET + 55197.0

# ---------- templates -> DR4 coefficients ----------
_src, _tpk = {}, {}
def template_peak(T):
    """Template phase of rest-frame V maximum: 0 for Hsiao, but the Nugent templates count days from explosion
    (V peak at ~11-19 d), so light-curve phases from peak must be shifted by this before evaluating them."""
    import sncosmo
    if T not in _src: _src[T] = sncosmo.get_source(TYPES[T])
    if T not in _tpk:
        s = _src[T]; p = np.arange(s.minphase(), min(s.maxphase(), 150.0), 0.25)
        _tpk[T] = float(p[np.argmax(sncosmo.Model(s).bandflux("bessellv", p))])
    return _tpk[T]

def sed(T, phase, z):
    """Observed-frame SED shape on WAVE (arbitrary normalisation, W nm^-1 m^-2 scale); phase = rest-frame days
    from V maximum."""
    if T == "hot":
        lam = WAVE * 1e-9 / (1 + z)                         # rest wavelength [m]
        f = 1 / lam ** 5 / (np.exp(6.626e-34 * 2.998e8 / (lam * 1.381e-23 * 15000.0)) - 1)
    else:
        ph0 = template_peak(T); s = _src[T]
        ph = float(np.clip(phase + ph0, s.minphase(), s.maxphase()))
        rest = WAVE * 10.0 / (1 + z)                       # Angstrom
        ok = (rest > s.minwave()) & (rest < s.maxwave())
        f = np.zeros_like(WAVE); f[ok] = s.flux(ph, rest[ok])
    f = np.clip(np.nan_to_num(f), 0, None)
    m = f[(WAVE > 500) & (WAVE < 800)].mean()
    return f / m * 1e-17 if m > 0 else f

_K = {}
def _simulate(F):
    """GaiaXPy DR4 simulator on the rows of F (n x len(WAVE)); returns (bp, rp) coefficient arrays."""
    from gaiaxpy import simulate
    df = pd.DataFrame(dict(source_id=np.arange(len(F)), flux=list(F)))
    out = simulate(df, sampling=WAVE, save_file=False, disable_info=True)
    out = out[0] if isinstance(out, tuple) else out
    pick = lambda p: next(c for c in out.columns if c.lower().startswith(p) and "coefficients" in c.lower() and "error" not in c.lower())
    out = out.set_index("source_id").loc[np.arange(len(F))]
    return np.vstack(out[pick("bp")].map(np.asarray)), np.vstack(out[pick("rp")].map(np.asarray))

def kernel(cache="xp_kernel.npz"):
    """The simulator is linear in the input SED (rebinning and a mean over linear instrument models), so it is
    evaluated once on unit spikes of the WAVE grid; coefficients of any SED are then K @ flux.  Verified against
    direct simulation on test SEDs (see check_kernel)."""
    if not _K:
        if os.path.exists(cache):
            z = np.load(cache); _K.update(bp=z["bp"], rp=z["rp"])
            if _K["bp"].shape[1] != len(WAVE) or _K["rp"].shape[1] != len(WAVE): raise SystemExit("kernel/WAVE mismatch")
        else:
            # spikes on a positive pedestal: the simulator treats zero flux as outside the input range
            base = np.full(len(WAVE), 1e-17)
            I = base[None, :] + np.eye(len(WAVE)) * 1e-17
            bp, rp = _simulate(np.vstack([base, I]))
            _K.update(bp=((bp[1:] - bp[0]) / 1e-17).T, rp=((rp[1:] - rp[0]) / 1e-17).T); np.savez(cache, **_K)
    return _K

def check_kernel():
    K = kernel(); F = np.array([sed("Ia", 0, 0.07), sed("IIP", 20, 0.1), sed("hot", 0, 0.05)])
    bp, rp = _simulate(F)
    err = max(np.abs(K["bp"] @ F.T - bp.T).max() / np.abs(bp).max(), np.abs(K["rp"] @ F.T - rp.T).max() / np.abs(rp).max())
    log("kernel check: max relative difference", err); return err

def coeffs(rows):
    """rows: list of (key, sed array) -> dict key -> (bp_coef, rp_coef)."""
    K = kernel()
    return {k: (K["bp"] @ f, K["rp"] @ f) for k, f in rows}

# ---------- data ----------
_SNIFF = [(b"PK\x03\x04", "zip"), (b"SIMPLE", "fits"), (b"PAR1", "parquet"), (b"# %ECSV", "ecsv"),
          (b"<?xml", "xml"), (b"<VOTABLE", "xml")]

def _epoch_files(sid, xpdir, tmp):
    """Every readable file saved for sid (DataLink products, any extension), zips expanded, with the extension
    GaiaXPy's reader needs inferred from the content."""
    import zipfile, gzip
    out = []
    def add(name, data):
        if data[:2] == b"\x1f\x8b": data = gzip.decompress(data)
        ext = next((e for m, e in _SNIFF if data.lstrip()[:len(m)] == m), "csv")
        if ext == "zip":
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                for n in z.namelist():
                    if not n.endswith("/"): add(f"{name}_{len(out)}", z.read(n))
            return
        q = os.path.join(tmp, f"{name}_{len(out)}.{ext}"); open(q, "wb").write(data); out.append(q)
    for f in sorted(glob.glob(os.path.join(xpdir, f"{sid}.*"))):
        add(os.path.basename(f).replace(".", "_"), open(f, "rb").read())
    return out

def load_source(sid, xpdir, calib):
    """Epoch spectra of one source -> list of transits, each with the forward-model matrices M = a_ij @ design."""
    import tempfile
    from gaiaxpy.xp_epoch_spectra import load_epoch_spectra, evaluate_aij, evaluate_design
    sid_i = int(sid); spectra, seen = [], set()
    with tempfile.TemporaryDirectory() as tmp:
        files = _epoch_files(sid, xpdir, tmp)
        for f in files:                       # mean-spectrum or link files that are not epoch spectra are skipped
            try: by = load_epoch_spectra(f, source_ids=sid_i, disable_info=True)
            except Exception as ex: log(f"  {os.path.basename(f)}: not epoch spectra ({type(ex).__name__})"); continue
            for ep in by.get(sid_i, []):
                if (ep.transit_id, ep.xp) not in seen: seen.add((ep.transit_id, ep.xp)); spectra.append(ep)
    if not spectra:
        if files: raise ValueError(f"{len(files)} file(s) for {sid} but none holds epoch spectra")
        by = load_epoch_spectra(sid_i, disable_info=True)            # Gaia archive
        spectra = list(by.get(sid_i, []))
    tab = evaluate_design(evaluate_aij({sid_i: spectra}, calib, full=True, disable_info=True), disable_info=True)
    E = []
    for _, r in tab.iterrows():
        e = dict(tid=int(r.transit_id), mjd=transit_mjd(r.transit_id), M=[], y=[], w=[])
        for band in ("bp", "rp"):
            sp, aij, des = r[f"{band}_epoch_spectrum"], r[f"{band}_a_ij"], r[f"{band}_design"]
            if any(x is None or (isinstance(x, float) and np.isnan(x)) for x in (sp, aij, des)): continue
            M = np.asarray(aij, float) @ np.asarray(des, float)         # (n_samples, n_coefficients)
            y, s = np.asarray(sp.flux, float), np.asarray(sp.flux_error, float)
            ok = ~sp.outlier_mask & np.isfinite(y) & np.isfinite(s) & (s > 0) & np.all(np.isfinite(M), axis=1)
            if ok.sum() < 10: continue                                  # whole transit rejected upstream
            e["M"].append((band, M[ok])); e["y"].append(y[ok]); e["w"].append(1 / s[ok])
        if e["M"]: E.append(e)
    return E

def design(e, cb, cr):
    """Predicted samples of transit e for coefficient vectors (cb for BP, cr for RP)."""
    return np.concatenate([M @ (cb if b == "bp" else cr) for b, M in e["M"]])

def yw(e): return np.concatenate(e["y"]), np.concatenate(e["w"])

# ---------- fits ----------
def fit_host(Q, nb, nr):
    """Host coefficients from quiet transits with per-transit scale, by alternating least squares."""
    s = np.ones(len(Q))
    for it in range(4):
        rows, rhs = [], []
        for k, e in enumerate(Q):
            y, w = yw(e); blocks = []
            for b, M in e["M"]:
                Z = np.zeros((M.shape[0], nb + nr))
                if b == "bp": Z[:, :nb] = M
                else: Z[:, nb:] = M
                blocks.append(Z)
            rows.append(np.vstack(blocks) * (s[k] * w)[:, None]); rhs.append(y * w)
        c, *_ = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)
        cb, cr = c[:nb], c[nb:]
        for k, e in enumerate(Q):
            y, w = yw(e); h = design(e, cb, cr)
            s[k] = np.sum(w * w * h * y) / max(np.sum(w * w * h * h), 1e-30)
    return cb, cr

def epoch_fit(y, w, h, t):
    """min ||w (y - s h - a t)|| with a >= 0; returns chi2, s, a."""
    A = np.vstack([h * w, t * w]).T; b = y * w
    (s, a), *_ = np.linalg.lstsq(A, b, rcond=None)
    if a < 0:
        a = 0.0; s = np.sum(w * w * h * y) / max(np.sum(w * w * h * h), 1e-30)
    r = b - A @ np.array([s, a]); return float(r @ r), s, a

def classify(row, xpdir, calib, outdir):
    sid = str(row.source_id)
    E = load_source(sid, xpdir, calib)
    return fit_epochs(E, row, outdir)

def fit_epochs(E, row, outdir=None):
    """The whole decision chain on already-loaded transits E (used unchanged by inject_xp.py for gate G-inj)."""
    sid = str(row.source_id)
    if len(E) < 2: return [dict(source_id=sid, note=f"only {len(E)} transits")]
    nb = next(M.shape[1] for e in E for b, M in e["M"] if b == "bp")
    nr = next(M.shape[1] for e in E for b, M in e["M"] if b == "rp")
    t0, tnd = float(row.mjd_peak), float(row.mjd_nondet)
    Q = [e for e in E if e["mjd"] < tnd or e["mjd"] > t0 + 400]
    # Gaia-alerted controls are usually their own Gaia source, which exists only while the supernova was bright, so
    # they have no quiet transits: they are fitted host-free (supernova template only), which tests the spectral
    # discrimination; host contamination is tested separately by gate G-inj.  Targets always need a host model.
    hostfree = len(Q) < 4 and str(row.role).startswith("control")
    if len(Q) < 4 and not hostfree: return [dict(source_id=sid, note=f"only {len(Q)} quiet transits")]
    if len(E) < 6 and not hostfree: return [dict(source_id=sid, note=f"only {len(E)} transits")]
    if hostfree: cb, cr = np.zeros(nb), np.zeros(nr)
    else: cb, cr = fit_host(Q, nb, nr)
    # error calibration: reduced chi^2 of the quiet transits about the host model (per-transit scale refitted);
    # every chi^2 below is divided by it when > 1, so Delta chi^2 thresholds are not inflated by underestimated errors
    cq = 0.0 if hostfree else sum(epoch_fit(*yw(e), design(e, cb, cr), np.zeros(sum(len(y) for y in e["y"])))[0] for e in Q)
    nq = sum(sum(len(y) for y in e["y"]) for e in Q) - (nb + nr) - len(Q)
    s2 = 1.0 if hostfree else max(1.0, cq / max(nq, 1))
    zspec = bool(getattr(row, "z_spec", True)) if pd.notna(getattr(row, "z_spec", True)) else False
    if pd.notna(row.z) and float(row.z) > 0:     # spectroscopic z fixed; photometric z searched within +-0.05
        z0 = float(row.z)
        zs = [z0] if zspec else sorted({z0, *[float(z) for z in Z_GRID if abs(z - z0) <= 0.05]})
    else: zs = list(Z_GRID)
    F = [e for e in E if tnd <= e["mjd"] <= t0 + 150]
    if not F: return [dict(source_id=sid, note="no transits in the flare window")]
    H = [design(e, cb, cr) for e in F]; YW = [yw(e) for e in F]
    chi_null = sum(epoch_fit(y, w, h, np.zeros_like(h))[0] for (y, w), h in zip(YW, H)) / s2
    res = []
    for z in zs:
        for dt in DT_GRID:
            ph = [(e["mjd"] - t0 - dt) / (1 + z) for e in F]
            use = [i for i, p in enumerate(ph) if PHASE_WIN[0] <= p <= PHASE_WIN[1]]
            if len(use) < 2: continue
            lib = coeffs([((T, i), sed(T, ph[i], z)) for T in TYPES for i in use])
            for T in TYPES:
                chi = 0.0; amps = []
                for i in range(len(F)):
                    y, w = YW[i]
                    if i in use:
                        c2, s, a = epoch_fit(y, w, H[i], design(F[i], *lib[(T, i)])); amps.append(a)
                    else:
                        c2, s, a = epoch_fit(y, w, H[i], np.zeros_like(H[i]))
                    chi += c2
                res.append(dict(source_id=sid, type=T, z=z, dt=dt, chi2=chi / s2, n_flare=len(use), amps=amps))
    R = pd.DataFrame(res)
    if R.empty: return [dict(source_id=sid, note="no flare transits inside the template phase window")]
    if hostfree:   # no quiet transits to calibrate errors: use the best fit's reduced chi^2 instead (conservative)
        nsamp = sum(len(YW[i][0]) for i in range(len(F))); s2 = max(1.0, R.chi2.min() / max(nsamp - 2 * len(F), 1))
        R["chi2"] = R.chi2 / s2; chi_null = chi_null / s2
    best = R.loc[R.groupby("type").chi2.idxmin()].sort_values("chi2")
    out = []
    for r in best.itertuples():
        out.append(dict(source_id=sid, tns_name=row.tns_name, role=row.role, type=r.type, z=r.z, dt=r.dt,
                        chi2=r.chi2, chi2_null=chi_null, n_flare=r.n_flare, n_quiet=len(Q), err_scale2=s2,
                        snr=float(np.sqrt(max(chi_null - best.chi2.min(), 0))), hostfree=hostfree))
    if outdir is not None:
        np.savez(os.path.join(outdir, f"{sid}.npz"), grid=R.drop(columns="amps").to_records(index=False),
                 cb=cb, cr=cr, flare_mjd=[e["mjd"] for e in F])
    return out

def main():
    targets, xpdir, calib_path, outdir = sys.argv[1:5]
    os.makedirs(outdir, exist_ok=True)
    from gaiaxpy.xp_epoch_spectra import load_calibration_libraries
    calib = load_calibration_libraries(calib_path)
    if check_kernel() > 5e-3: raise SystemExit("simulator is not linear enough for the kernel shortcut")
    T = pd.read_csv(targets, dtype={"source_id": str})
    rows = []
    for r in T.itertuples():
        t = time.time()
        try: got = classify(r, xpdir, calib, outdir)
        except Exception as e:
            got = [dict(source_id=r.source_id, note=f"ERROR {type(e).__name__}: {str(e)[:200]}")]
            log(f"ERROR {type(e).__name__}: {str(e)[:200]}"); traceback.print_exc()
        for g in got: g.setdefault("tns_name", r.tns_name); g.setdefault("role", r.role)
        rows += got
        shown = [(g.get("type"), round(g.get("chi2", np.nan), 1)) for g in got][:6] if str(r.role).startswith("control") else "(sealed)"
        log(r.tns_name, r.role, f"{time.time()-t:.0f}s", shown, "" if shown == "(sealed)" else got[0].get("note", ""))
        pd.DataFrame(rows).to_csv(os.path.join(outdir, "fits.csv"), index=False)
    log("DONE", len(T))

if __name__ == "__main__":
    main()
