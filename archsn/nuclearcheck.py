"""SearchChev channel 21: nuclear-transient (TDE / AGN flare) classifier for the TNS-reported Gaia DR4 archival transients.

Rules (thresholds, label order) are pre-registered in archsn/NUCLEAR_PLAN.md; this file implements them and reuses the
checks of archsn/sncheck.py unchanged (C1-C15), archsn/xpfit.py (epoch XP forward model) and archsn/lcfit.py.

usage:
  python archsn/nuclearcheck.py OUTDIR [--only NAME [NAME ...]] [--index I] [--targets PATH] [--calib CALIB.h5]
                                [--xpdir DIR] [--budget SECONDS]
  python archsn/nuclearcheck.py --list [--targets PATH]            JSON list of names (indices for a sealed list)
  python archsn/nuclearcheck.py --merge OUTDIR INDIR [INDIR ...]   combine per-object JSON into summary.csv/SUMMARY.md

--targets: CSV or parquet with source_id and either mjd_nondet/mjd_peak or t_peak (Gaia days); ra/dec and tns_name are
optional (looked up in Gaia DR4 / replaced by an index tag).  A path ending in .age is decrypted in memory with the
key in env SEARCHCHEV_AGE_KEY; the run is then PRIVATE: nothing identifying (name, position, source_id) is logged or
written in clear, outputs are tagged pNNNN, and the workflow seals every output file before publishing.
"""
import os, sys, io, json, time, math, argparse, threading, traceback, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sncheck as S

PRIVATE = False
SNPUB = {}
OUT = None
LOGF = None
T_MIN_XP_SNR = 5.0
LABELS = ["strong TDE candidate", "AGN flare", "ambiguous nuclear transient", "nuclear, SN-consistent",
          "off-nuclear (see sncheck)", "insufficient data"]


def log(*a):
    msg = " ".join(map(str, a))
    if PRIVATE:                     # private run: keep only the leading word(s) of a message, never numbers or notes
        msg = " ".join(msg.split()[:2])
    s = time.strftime("%H:%M:%S ") + msg
    print(s, flush=True)
    if LOGF: LOGF.write(s + "\n"); LOGF.flush()


def _clean(v):
    if isinstance(v, dict): return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)): return [_clean(x) for x in v]
    if isinstance(v, (np.bool_,)): return bool(v)
    if isinstance(v, (np.integer,)): return int(v)
    if isinstance(v, (np.floating, float)):
        v = float(v); return None if not np.isfinite(v) else round(v, 6)
    if isinstance(v, np.ndarray): return _clean(v.tolist())
    return v


def R(test, outcome, note="", **kw):
    d = dict(test=test, outcome=outcome, note=note); d.update(kw); return _clean(d)


# ------------------------------------------------------------------------------------------------ targets
def load_targets(path):
    global PRIVATE
    if path.endswith(".age"):
        from pyrage import x25519, decrypt
        k = x25519.Identity.from_str(os.environ["SEARCHCHEV_AGE_KEY"].strip())
        blob = decrypt(open(path, "rb").read(), [k]); PRIVATE = True
        D = pd.read_parquet(io.BytesIO(blob)) if blob[:4] == b"PAR1" else pd.read_csv(io.BytesIO(blob), dtype={"source_id": str})
    elif path.endswith(".parquet"):
        D = pd.read_parquet(path)
    else:
        D = pd.read_csv(path, dtype={"source_id": str})
    D = D.copy(); D["source_id"] = D.source_id.astype("int64").astype(str) if D.source_id.dtype != object else D.source_id
    if "mjd_peak" not in D and "t_peak" in D: D["mjd_peak"] = D.t_peak.astype(float) + 55197.0
    if "mjd_nondet" not in D: D["mjd_nondet"] = D.mjd_peak.astype(float) - 60.0
    if "mjd_disc" not in D: D["mjd_disc"] = D.mjd_peak
    D = D.reset_index(drop=True)
    if PRIVATE or "tns_name" not in D: D["tns_name"] = [f"p{i:04d}" for i in range(len(D))]
    D["idx"] = np.arange(len(D))
    F = pd.read_csv(os.path.join(HERE, "target_files.csv"), dtype={"source_id": str})
    Z = pd.read_csv(os.path.join(HERE, "host_z.csv"), dtype={"source_id": str})
    if "file" not in D: D = D.merge(F[["source_id", "file"]], on="source_id", how="left")
    if "z" not in D: D = D.merge(Z, on="source_id", how="left")
    return D.sort_values("idx").reset_index(drop=True)


def gaia_radec(sid):
    import requests
    q = f"SELECT ra, dec FROM gaiadr4.gaia_source WHERE source_id = {int(sid)}"
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=90, headers=S.UA,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    d = S._csv(r.text) if r.status_code < 400 else pd.DataFrame()
    if not len(d): raise S.Unavailable("no Gaia DR4 position")
    return float(d.ra.iloc[0]), float(d.dec.iloc[0])



# ------------------------------------------------------------------------------------------------ epoch astrometry access
DL_TIMEOUT, DL_SLEEPS = 300, (0, 30, 90)        # ESA DataLink: 3 tries, 300 s read timeout, growing back-off
_http0 = S.http


def _http(url, params=None, timeout=120, tries=3, binary=False):
    if "data-server" not in url: return _http0(url, params, timeout=timeout, tries=tries, binary=binary)
    last = None
    for w in DL_SLEEPS:
        time.sleep(w)
        try: return _http0(url, params, timeout=max(timeout, DL_TIMEOUT), tries=1, binary=binary)
        except S.Unavailable as e: last = e
    raise last


S.http = _http
_fetch0 = S.fetch_epoch_astrometry
ASTRO = dict(cache=None, seed=None, tag=None, used=None)


def _fetch_cached(sid, adir):
    """Epoch astrometry, in order: raw DataLink file in the astrometry cache (actions/cache, keyed by source_id), the
    per-transit table a previous nuclear run published (transits_<tag>.csv; transits() reproduces it exactly), then
    a fresh DataLink fetch (saved to the cache)."""
    import glob, shutil
    cd = ASTRO["cache"]
    if cd:
        for f in sorted(glob.glob(os.path.join(cd, f"epoch_astrometry_{sid}.*"))):
            try:
                c = S.per_ccd(S.parse_epoch_astrometry(open(f, "rb").read()))
                ASTRO["used"] = "raw cache"; log("   C2 epoch astrometry from cache"); return c, "cache " + os.path.basename(f).split(".")[-1], []
            except Exception as e:
                log("   cached astrometry unreadable", type(e).__name__)
    if ASTRO["seed"] and ASTRO["tag"]:
        fs = sorted(glob.glob(os.path.join(ASTRO["seed"], "**", f"transits_{ASTRO['tag']}.csv"), recursive=True))
        if fs:
            A = pd.read_csv(fs[0], dtype={"transit": str})
            if {"transit", "mjd", "psi", "al", "eal"} <= set(A.columns) and len(A):
                c = pd.DataFrame(dict(transit=A.transit.astype(str), t=A.mjd, psi=A.psi, al=A.al, eal=A.eal, used=1.0,
                                      pfa=np.nan, mjd=A.mjd))
                ASTRO["used"] = "published transit table"; log("   C2 epoch astrometry from published transit table")
                return c, "published transits table", []
    c, how, types = _fetch0(sid, adir)
    ASTRO["used"] = "fresh DataLink"
    if cd:
        os.makedirs(cd, exist_ok=True)
        for f in glob.glob(os.path.join(adir, f"epoch_astrometry_{sid}.*")): shutil.copy(f, cd)
    return c, how, types


S.fetch_epoch_astrometry = _fetch_cached


def load_sncheck(d):
    """Published sncheck results (archsn-results/sncheck): per-object dict of check -> fields, plus C4_z."""
    out = {}
    if not d or not os.path.exists(os.path.join(d, "checks.csv")): return out
    C = pd.read_csv(os.path.join(d, "checks.csv"), dtype={"source_id": str})
    for (n, ch), x in C.groupby(["tns_name", "check"]):
        r = {k: v for k, v in x.iloc[0].to_dict().items() if not (isinstance(v, float) and not np.isfinite(v))}
        for k, v in list(r.items()):
            if isinstance(v, str) and v in ("True", "False"): r[k] = v == "True"
        out.setdefault(n, {})[ch] = _clean(r)
        out[n]["_sid"] = str(x.iloc[0].get("source_id", ""))
    if os.path.exists(os.path.join(d, "summary.csv")):
        Sm = pd.read_csv(os.path.join(d, "summary.csv"))
        for _, r in Sm.iterrows():
            z = r.get("C4_z")
            if pd.notna(z): out.setdefault(r.tns_name, {})["C4_z"] = float(z)
    for n, v in out.items():
        if "C4" in v: v["C4_note"] = v["C4"].get("note", "")
    return out


# ------------------------------------------------------------------------------------------------ TDE model (sncosmo)
_TDE = {}


def tde_source(law):
    """Constant-T blackbody x (Gaussian rise, exponential or t^-5/3 decline); phase 0 = peak (rest frame)."""
    if law in _TDE: return _TDE[law]
    import sncosmo

    class TDESource(sncosmo.Source):
        _param_names = ["amplitude", "sigma", "tau", "logT"]
        param_names_latex = ["A", r"\sigma", r"\tau", r"\log T"]

        def __init__(self):
            self.name = f"tde-{law}"; self.version = "1"
            self._parameters = np.array([1e-16, 15.0, 60.0, 4.3])

        def minphase(self): return -300.0
        def maxphase(self): return 2000.0
        def minwave(self): return 500.0
        def maxwave(self): return 40000.0

        def _flux(self, phase, wave):
            A, sig, tau, lt = self._parameters
            ph = np.atleast_1d(np.asarray(phase, float))
            shape = np.where(ph < 0, np.exp(-0.5 * (ph / sig) ** 2),
                             np.exp(-np.clip(ph, 0, None) / tau) if law == "exp"
                             else ((np.clip(ph, 0, None) + tau) / tau) ** (-5.0 / 3.0))
            T = 10 ** lt; lam = np.asarray(wave, float) * 1e-10
            x = np.clip(6.62607e-34 * 2.99792e8 / (lam * 1.380649e-23 * T), 1e-8, 700)
            x0 = 6.62607e-34 * 2.99792e8 / (5000e-10 * 1.380649e-23 * T)
            bb = (5000e-10 / lam) ** 5 * np.expm1(min(x0, 700)) / np.expm1(x)
            return A * shape[:, None] * bb[None, :]

    _TDE[law] = TDESource()
    return _TDE[law]


def fit_tde(data, tpk, zfix, zlo=0.01, zhi=0.4):
    """Best TDE-model fit (exp and power law) on an sncosmo data table.  Returns list of dicts."""
    import sncosmo
    out = []
    for law in ("exp", "pl"):
        model = sncosmo.Model(source=tde_source(law))
        pars = ["t0", "amplitude", "sigma", "tau", "logT"]
        bounds = dict(t0=(tpk - 60, tpk + 30), sigma=(3, 60), tau=(10, 400), logT=(4.0, np.log10(5e4)))
        if zfix is not None: model.set(z=zfix)
        else: pars = ["z"] + pars; bounds["z"] = (zlo, zhi); model.set(z=0.1)
        best = None
        for dt in (-10, 5):
            for tau0 in (40.0, 120.0):
                for lt in (4.15, 4.45):
                    model.set(t0=tpk + dt, tau=tau0, sigma=15.0, logT=lt)
                    try:
                        r, fm = sncosmo.fit_lc(data, model, pars, bounds=bounds, modelcov=False, guess_t0=False, guess_z=False)
                        if best is None or r.chisq < best[0].chisq: best = (r, fm)
                    except Exception:
                        continue
        if best is None: out.append(dict(model=f"tde-{law}", note="fit failed")); continue
        r, fm = best
        out.append(dict(model=f"tde-{law}", chi2=float(r.chisq), ndof=int(r.ndof), t0=float(fm.get("t0")),
                        z=float(fm.get("z")), sigma=float(fm.get("sigma")), tau=float(fm.get("tau")),
                        T=float(10 ** fm.get("logT")), fm=fm))
    return out


_COL = {}


def bb_colour_table(z):
    """Synthetic Gaia BP-RP (Vega) of a blackbody vs T at redshift z."""
    key = round(float(z), 3)
    if key in _COL: return _COL[key]
    import sncosmo
    m = sncosmo.Model(source=tde_source("exp")); m.set(z=key, t0=0.0, amplitude=1e-15)
    Ts = np.logspace(np.log10(3e3), 5, 60); c = []
    for T in Ts:
        m.set(logT=np.log10(T))
        c.append(float(m.bandmag("gaia::gbp", "vega", 0.0) - m.bandmag("gaia::grp", "vega", 0.0)))
    _COL[key] = (Ts, np.array(c)); return _COL[key]


def T_of_colour(col, z):
    Ts, c = bb_colour_table(z)              # colour decreases with T
    if not np.isfinite(col): return np.nan
    if col <= c[-1]: return float(Ts[-1])
    if col >= c[0]: return float(Ts[0])
    return float(np.interp(col, c[::-1], Ts[::-1]))


# ------------------------------------------------------------------------------------------------ N tests
def n0_sufficiency(T, ctx):
    lc, alc = ctx.get("lc"), ctx.get("atlas")
    lo, hi = T["mjd_nondet"], T["mjd_peak"] + 200
    ng = na = 0
    if lc is not None:
        g = lc[(lc.band == "g") & (lc.mjd >= lo) & (lc.mjd <= hi)]
        ng = int((g.dflux / g.derr > 5).sum())
    if alc is not None:
        a = alc[(alc.mjd >= lo) & (alc.mjd <= hi)]
        na = int((a.flux / a.err > 5).sum())
    ok = lc is not None and (ng >= 3 or na >= 3)
    return R("N0", "PASS" if ok else "FAIL", f"{ng} Gaia G and {na} ATLAS flare points at S/N>5" +
             ("" if lc is not None else "; no Gaia light curve"), n_gaia_s5=ng, n_atlas_s5=na, has_gaia=lc is not None)


def n1_position(o):
    c2, c10 = o.get("C2", {}), o.get("C10", {})
    off = c2.get("outcome") == "PASS" or c10.get("outcome") == "PASS"
    nuc2 = nuc10 = False; why = []
    if c2.get("sep_mas") is not None and c2.get("sig_major_mas") is not None:
        sep = float(c2["sep_mas"]); smaj = float(c2["sig_major_mas"]); smin = float(c2.get("sig_minor_mas") or 0)
        span = float(c2.get("flare_psi_span_deg") or 0)
        two_d = span >= 30 and smaj < 10 * max(smin, 1e-9)
        sep_eff = 0.0 if sep < S.C2_FLOOR_MAS else sep
        nuc2 = bool(two_d and sep_eff + 2 * smaj < 100)
        why.append(f"C2 shift {sep:.1f}+-{smaj:.1f} mas, scan span {span:.0f} deg, 2-D={two_d}")
    else:
        why.append(f"C2 {c2.get('outcome', 'UNAVAILABLE')}")
    if c10.get("offset_arcsec") is not None:
        off10, z10, sm10 = float(c10["offset_arcsec"]), c10.get("offset_sig"), float(c10.get("sig_major_arcsec") or 9)
        nuc10 = bool(c10.get("ps1_extended") and (z10 is None or z10 <= 3) and off10 < 0.15 and sm10 < 0.10)
        why.append(f"C10 offset {off10:.3f}\" ({z10 if z10 is None else round(z10, 1)} sigma, sigma_major {sm10:.3f}\")")
    else:
        why.append(f"C10 {c10.get('outcome', 'UNAVAILABLE')}")
    # deviation 4: without a C2 position the Gaia source itself still bounds the flare: the flare light falls in the
    # Gaia window (12 x 12 samples, AC half-width 1.06"), so a Gaia mean position farther than 1.06" + 0.1" + 3 sigma
    # from an extended PS1 nucleus puts the flare > 0.1" off the nucleus.
    gm = c10.get("gaia_mean_minus_nucleus_arcsec")
    win_off = False
    if gm is not None and c10.get("ps1_extended") and not off:
        sg = math.sqrt(float(c10.get("ps1_pos_err") or 0.05) ** 2 + 2 * S.PS1_SYS ** 2 + S.FRAME_TIE ** 2)
        win_off = float(gm) > 1.06 + 0.1 + 3 * sg
        if win_off: why.append(f"Gaia source {float(gm):.2f}\" from the PS1 nucleus (> 1.06\" window half-width + 0.1\" + 3 sigma)")
    off = off or win_off
    status = "OFF" if off else ("YES" if (nuc2 or nuc10) else "UNKNOWN")
    return R("N1", status, "; ".join(why), nuclear_c2=nuc2, nuclear_c10=nuc10, off_nuclear=off, off_gaia_window=win_off)


def n2a_colour(T, ctx):
    lc = ctx.get("lc")
    if lc is None: return R("N2a", "UNAVAILABLE", "no Gaia light curve")
    tpk = T["mjd_peak"]
    w = lc[(lc.mjd >= T["mjd_nondet"]) & (lc.mjd <= tpk + 200)]
    bp, rp = w[w.band == "bp"].sort_values("mjd"), w[w.band == "rp"].sort_values("mjd")
    rows = []
    for _, r in bp.iterrows():
        if len(rp) == 0: break
        j = np.argmin(np.abs(rp.mjd.values - r.mjd))
        if abs(rp.mjd.values[j] - r.mjd) > 0.1: continue
        fb, eb, fr, er = r.dflux, r.derr, rp.dflux.values[j], rp.derr.values[j]
        if fb / eb < 3 or fr / er < 3: continue
        rows.append(dict(mjd=r.mjd, col=-2.5 * np.log10(fb / fr) + S.ZP["bp"] - S.ZP["rp"], ecol=1.0857 * np.hypot(eb / fb, er / fr)))
    C = pd.DataFrame(rows)
    zb = ctx.get("z_best"); z = float(zb["z"]) if zb and np.isfinite(zb.get("z", np.nan)) else 0.1
    zsrc = zb["kind"] if zb else "assumed 0.1"
    ebv = ctx.get("ebv"); dred = 1.34 * ebv if ebv is not None and np.isfinite(ebv) else 0.0
    if len(C) == 0: return R("N2a", "INCONCLUSIVE", "no BP/RP epoch pair at S/N>3 in the flare", n=0)
    C["col"] = C.col - dred
    C.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_nuc_colour.csv"), index=False)
    wgt = 1 / C.ecol ** 2; x = (C.mjd - tpk).values
    mean = float(np.sum(wgt * C.col) / wgt.sum()); emean = float(1 / np.sqrt(wgt.sum()))
    span = float(x.max() - x.min()) if len(C) else 0.0
    m = dict(n=len(C), span_d=span, mean_colour=mean, mean_colour_err=emean, z_used=z, z_src=zsrc, dered=dred)
    if len(C) >= 2 and span > 0:
        A = np.column_stack([np.ones(len(C)), x]); cov = np.linalg.inv(A.T @ (A * wgt.values[:, None]))
        p = cov @ (A.T @ (wgt * C.col)); chi = float(np.sum(wgt * (C.col - A @ p) ** 2)); dof = max(1, len(C) - 2)
        cov *= max(1.0, chi / dof); sl, esl = float(p[1]), float(np.sqrt(cov[1, 1]))
        if len(C) > 2: emean *= math.sqrt(max(1.0, chi / dof))
        m.update(slope_mag_per_100d=sl * 100, slope_err=esl * 100)
    else:
        sl = esl = np.nan
    Tc = T_of_colour(mean, z); Tblue = T_of_colour(mean - 2 * emean, z)
    m.update(T_col=Tc, T_col_2sig_hot=Tblue, mean_colour_err=emean)
    note = (f"BP-RP={mean:.2f}+-{emean:.2f} (dereddened {dred:.2f}) -> T_bb={Tc:.0f} K at z={z:.3f} ({zsrc}); "
            + (f"slope {sl * 100:+.2f}+-{esl * 100:.2f} mag/100 d over {span:.0f} d, {len(C)} epochs" if np.isfinite(sl) else f"{len(C)} epoch(s)"))
    if np.isfinite(sl) and sl / esl > 2 and sl * span > 0.3: return R("N2a", "FAIL", "reddens (SN-like cooling): " + note, **m)
    if Tblue < 1.0e4: return R("N2a", "FAIL", "too cool for a TDE (2 sigma hot bound < 1e4 K): " + note, **m)
    if len(C) >= 3 and span >= 30 and Tc >= 1.5e4 and np.isfinite(sl) and abs(sl * 100) + 2 * esl * 100 < 0.5:
        return R("N2a", "PASS", "hot and nearly constant colour: " + note, **m)
    return R("N2a", "INCONCLUSIVE", note, **m)


def sed_bb(Tk, z):
    import xpfit as X
    lam = X.WAVE * 1e-9 / (1 + z)
    f = 1 / lam ** 5 / np.expm1(np.clip(6.626e-34 * 2.998e8 / (lam * 1.381e-23 * Tk), 1e-8, 700))
    f = np.clip(np.nan_to_num(f), 0, None); mm = f[(X.WAVE > 500) & (X.WAVE < 800)].mean()
    return f / mm * 1e-17 if mm > 0 else f


BB_GRID = [6e3, 8e3, 1e4, 1.25e4, 1.5e4, 2e4, 2.5e4, 3e4, 4e4]


def n2b_xp(T, ctx, calib_path, xpdir):
    if not calib_path or not os.path.exists(calib_path):
        return R("N2b", "UNAVAILABLE", "GaiaXPy DR4 calibration library not available in this run")
    import xpfit as X
    X.log = log                      # xpfit's own log prints file names (source_id): route it through the private-aware log
    from types import SimpleNamespace
    from gaiaxpy.xp_epoch_spectra import load_calibration_libraries
    if "calib" not in _XPC: _XPC["calib"] = load_calibration_libraries(calib_path)
    X.kernel(os.path.join(HERE, "xp_kernel.npz"))
    try:
        E = X.load_source(T["source_id"], xpdir or os.path.join(OUT, "xp_none"), _XPC["calib"])
    except Exception as e:
        return R("N2b", "UNAVAILABLE", f"epoch spectra: {type(e).__name__}: {str(e)[:150]}")
    zb = ctx.get("z_best"); spec = bool(zb and zb["kind"] == "spec")
    row = SimpleNamespace(source_id=T["source_id"], tns_name=T["tns_name"], role="target", mjd_peak=T["mjd_peak"],
                          mjd_nondet=T["mjd_nondet"], z=float(zb["z"]) if zb else np.nan, z_spec=spec)
    fits = X.fit_epochs(E, row, None)
    ok = [f for f in fits if "chi2" in f]
    if not ok: return R("N2b", "INCONCLUSIVE", "xpfit: " + "; ".join(str(f.get("note")) for f in fits)[:200])
    fam = {}
    for f in ok:
        k = "II" if f["type"] in ("IIP", "IIL", "IIn") else f["type"]
        fam[k] = min(fam.get(k, np.inf), f["chi2"])
    snr = float(ok[0]["snr"]); hot = fam.get("hot", np.nan)
    sn_best = min(v for k, v in fam.items() if k != "hot")
    d_hot = float(sn_best - hot)                            # > 0 favours hot
    zfit = float([f for f in ok if f["type"] == "hot"][0]["z"])
    # constant-temperature blackbody grid, same host model and error scale as fit_epochs
    t0, tnd = float(row.mjd_peak), float(row.mjd_nondet)
    Q = [e for e in E if e["mjd"] < tnd or e["mjd"] > t0 + 400]
    nb = next(M.shape[1] for e in E for b, M in e["M"] if b == "bp"); nr = next(M.shape[1] for e in E for b, M in e["M"] if b == "rp")
    cb, cr = X.fit_host(Q, nb, nr)
    cq = sum(X.epoch_fit(*X.yw(e), X.design(e, cb, cr), np.zeros(sum(len(y) for y in e["y"])))[0] for e in Q)
    nq = sum(sum(len(y) for y in e["y"]) for e in Q) - (nb + nr) - len(Q); s2 = max(1.0, cq / max(nq, 1))
    Fl = [e for e in E if tnd <= e["mjd"] <= t0 + 150]
    H = [X.design(e, cb, cr) for e in Fl]; YW = [X.yw(e) for e in Fl]
    lib = X.coeffs([(Tk, sed_bb(Tk, zfit)) for Tk in BB_GRID])
    bb = {Tk: sum(X.epoch_fit(y, w, h, X.design(e, *lib[Tk]))[0] for (y, w), h, e in zip(YW, H, Fl)) / s2 for Tk in BB_GRID}
    Tbest = min(bb, key=bb.get); hot_min = min(bb[t] for t in BB_GRID if t >= 1.5e4)
    m = dict(snr=snr, n_flare=ok[0].get("n_flare"), n_quiet=ok[0].get("n_quiet"), z_fit=zfit,
             chi2_family={k: float(v) for k, v in fam.items()}, dchi2_sn_minus_hot=d_hot,
             bb_chi2={str(int(k)): float(v) for k, v in bb.items()}, T_bb_best=Tbest)
    note = f"XP S/N={snr:.1f}; Delta chi2(best SN - hot)={d_hot:.1f}; blackbody best T={Tbest:.0f} K"
    if snr >= T_MIN_XP_SNR and d_hot >= 25 and Tbest >= 1.5e4: return R("N2b", "PASS", "hot blackbody preferred: " + note, **m)
    if snr >= T_MIN_XP_SNR and d_hot <= -25: return R("N2b", "FAIL", "SN template preferred: " + note, **m)
    if snr >= T_MIN_XP_SNR and Tbest <= 8e3 and hot_min - bb[Tbest] >= 9:     # S/N cut: deviation 5
        return R("N2b", "FAIL", "cool blackbody: " + note, **m)
    return R("N2b", "INCONCLUSIVE", note, **m)


_XPC = {}


def resolve_z(T, ctx, o, sn_pub):
    """Host redshift for N2-N4 when C4 did not give one (VizieR sweep slow or down): host_z.csv, C1/C15 host spectra
    taken outside the flare (GALAXY/QSO, zwarning 0, 0.001 < z < 1.5), then the published sncheck C4 redshift."""
    zb = ctx.get("z_best")
    if zb is not None and np.isfinite(zb.get("z", np.nan)) and zb["kind"] == "spec": return zb
    cands = []
    if ctx.get("hostz") is not None and np.isfinite(ctx["hostz"][0]):
        cands.append(dict(z=float(ctx["hostz"][0]), src=f"host_z.csv:{ctx['hostz'][1]}", kind="spec"))
    for sp in list(ctx.get("spectra", [])) + list(ctx.get("c15_spectra", [])):
        try: z = float(sp.get("z"))
        except Exception: continue
        if not sp.get("in_window") and str(sp.get("cls", "")).upper() in ("GALAXY", "QSO") and 0.001 < z < 1.5 \
                and int(sp.get("zwarning") or 0) == 0:
            cands.append(dict(z=z, src=f"{sp['survey']} {sp['id']} ({sp['cls']})", kind="spec"))
    pz = (sn_pub or {}).get("C4_z")
    if pz is not None and np.isfinite(pz):
        kind = "spec" if "(spec)" in str((sn_pub or {}).get("C4_note", "")) else "phot"
        cands.append(dict(z=float(pz), src="published sncheck C4", kind=kind))
    spec = [c for c in cands if c["kind"] == "spec"]
    best = spec[0] if spec else (zb if zb is not None else (cands[0] if cands else None))
    if best is not None:
        ctx["z_best"] = best
        if best["kind"] == "spec": ctx["z_spec"] = float(best["z"])
    return best


def n3_lum(o, ctx):
    zb = ctx.get("z_best"); mpk = ctx.get("m_peak_G")
    if zb is None or not np.isfinite(zb.get("z", np.nan)):
        return R("N3", "INCONCLUSIVE", "no host redshift (C4: " + str(o.get("C4", {}).get("note", ""))[:120] + ")")
    if mpk is None or not np.isfinite(mpk): return R("N3", "INCONCLUSIVE", "no Gaia peak magnitude")
    from astropy.cosmology import Planck18
    z = float(zb["z"]); kind = zb["kind"]; ebv = ctx.get("ebv")
    ag = 2.59 * ebv if ebv is not None and np.isfinite(ebv) else 0.0
    M = float(mpk - Planck18.distmod(z).value - ag)
    m = dict(M_peak_G=M, z=z, z_kind=kind, z_src=zb.get("src"), m_peak_G=mpk, A_G=ag)
    note = f"M_G,peak={M:.2f} ({kind}-z {z:.4f}, {zb.get('src')}; brightest Gaia transit, no K-correction)"
    if -22 <= M <= -18: return R("N3", "PASS", note + (" (photo-z)" if kind != "spec" else ""), **m)
    lim = (-17, -23) if kind == "spec" else (-16, -24)
    if M > lim[0] or M < lim[1]: return R("N3", "FAIL", note, **m)
    return R("N3", "INCONCLUSIVE", note, **m)


def n4_shape(T, ctx, o):
    """N4a: SN templates (C3 set) vs TDE model on the C3 data table; N4b: long decline fits."""
    out = {}
    c3 = o.get("C3", {})
    d, data = S.fit_table(T, ctx)
    zb = ctx.get("z_best"); zfix = ctx.get("z_spec")
    m = {}
    if data is None or len(d) < 6 or c3.get("salt3_chi2") is None:
        out["N4a"] = R("N4a", "INCONCLUSIVE", f"no C3 SN fit to compare ({c3.get('outcome')}: {str(c3.get('note', ''))[:100]})")
    else:
        tf = fit_tde(data, T["mjd_peak"], zfix)
        good = [t for t in tf if "chi2" in t]
        if not good: out["N4a"] = R("N4a", "INCONCLUSIVE", "TDE model fits failed")
        else:
            bt = min(good, key=lambda t: t["chi2"])
            sn_raw = min(float(c3["salt3_chi2"]), float(c3.get("best_cc_chi2", np.inf)))
            s2 = max(1.0, min(float(c3.get("err_scale2") or 1.0), bt["chi2"] / max(bt["ndof"], 1)))   # plan: best reduced chi2 of all models
            delta = (sn_raw - bt["chi2"]) / s2
            tau_rest = bt["tau"]           # model phase is rest frame
            m = dict(delta_chi2_sn_minus_tde=delta, sn_chi2=sn_raw, tde_chi2=bt["chi2"], tde_ndof=bt["ndof"],
                     tde_law=bt["model"], tde_tau_rest=tau_rest, tde_sigma_rest=bt["sigma"], tde_T=bt["T"], tde_z=bt["z"],
                     err_scale2=s2, best_sn=("salt3" if float(c3["salt3_chi2"]) <= float(c3.get("best_cc_chi2", np.inf)) else c3.get("best_cc")),
                     **{f"{t['model']}_chi2": t["chi2"] for t in good}, **{f"{t['model']}_tau": t["tau"] for t in good})
            out["N4a"] = R("N4a", "INFO", f"Delta chi2(best SN - TDE)={delta:.1f} ({bt['model']}, tau_rest={tau_rest:.0f} d, "
                           f"T={bt['T']:.0f} K); C3 {c3.get('outcome')}", **m)
            _plot_tde(T, d, bt)
    out["N4b"] = n4b_decline(T, ctx, zb)
    a, b = out["N4a"], out["N4b"]
    dl = a.get("delta_chi2_sn_minus_tde"); ok_b = (b.get("n_post") or 0) >= 3 and (b.get("span_post") or 0) >= 60
    shape_ok = a.get("tde_law") == "tde-pl" or (a.get("tde_tau_rest") or 0) >= 30
    fast = b.get("tau_rest") is not None and b.get("tau_rest_err") is not None and (b.get("n_post") or 0) >= 3 \
        and b["tau_rest"] + 2 * b["tau_rest_err"] < 30
    if dl is not None and dl >= 10 and shape_ok and ok_b: c = "PASS"
    elif (dl is not None and dl <= -10) or fast: c = "FAIL"
    else: c = "INCONCLUSIVE"
    out["c"] = R("c", c, f"N4a: {a['note'][:160]} | N4b: {b['note'][:160]}")
    return out


def n4b_decline(T, ctx, zb):
    from scipy.optimize import curve_fit
    lc, alc = ctx.get("lc"), ctx.get("atlas")
    if lc is None: return R("N4b", "UNAVAILABLE", "no Gaia light curve")
    g = lc[(lc.band == "g") & (lc.mjd >= T["mjd_nondet"]) & (lc.mjd <= T["mjd_peak"] + 600) & np.isfinite(lc.dflux)]
    if g.empty: return R("N4b", "INCONCLUSIVE", "no G points")
    tp = float(g.mjd.values[np.argmax(g.dflux.values)])
    G = g[g.mjd >= tp - 0.5]
    t = list(G.mjd.values); f = list(G.dflux.values); e = list(G.derr.values); src = [0] * len(G)
    if alc is not None:
        a = alc[(alc.band == "o") & (alc.mjd >= tp) & (alc.mjd <= tp + 600)]
        t += list(a.mjd.values); f += list(a.flux.values); e += list(a.err.values); src += [1] * len(a)
    t, f, e, src = map(np.asarray, (t, f, e, src))
    z = float(zb["z"]) if zb and np.isfinite(zb.get("z", np.nan)) else 0.0
    npost = int(((src == 0) & (t > tp + 1)).sum() + ((src == 1) & (f / e > 3)).sum())
    span = float(t[f / e > 3].max() - tp) if (f / e > 3).any() else 0.0
    m = dict(n_post=npost, span_post=span, t_peak_obs=tp, n_gaia=int((src == 0).sum()), n_atlas_o=int((src == 1).sum()))
    if len(t) < 4 or npost < 3: return R("N4b", "INCONCLUSIVE", f"{npost} post-peak points", **m)
    A0 = float(f[src == 0].max())
    def expm(x, A, tau, r): return np.where(src == 1, r, 1.0) * A * np.exp(-(x - tp) / tau)
    def plm(x, A, td, r): return np.where(src == 1, r, 1.0) * A * (np.clip(x - tp + td, 1e-3, None) / td) ** (-5 / 3)
    res = {}
    for name, fn, p0, bnd in (("exp", expm, [A0, 60, 1.0], ([0, 2, 1e-4], [np.inf, 3000, 1e4])),
                              ("pl", plm, [A0, 40, 1.0], ([0, 1, 1e-4], [np.inf, 2000, 1e4]))):
        try:
            p, C = curve_fit(fn, t, f, p0=p0, sigma=e, absolute_sigma=True, bounds=bnd, maxfev=20000)
            chi = float(np.sum(((f - fn(t, *p)) / e) ** 2)); res[name] = (p, C, chi)
        except Exception as ex:
            res[name] = None
    if res.get("exp") is None: return R("N4b", "INCONCLUSIVE", "exponential fit failed", **m)
    p, C, chi = res["exp"]; dof = max(1, len(t) - 3); sc = math.sqrt(max(1.0, chi / dof))
    tau, etau = p[1] / (1 + z), math.sqrt(max(C[1, 1], 0)) * sc / (1 + z)
    m.update(tau_rest=tau, tau_rest_err=etau, chi2_exp=chi, dof=dof, z_used=z,
             chi2_pl=res["pl"][2] if res.get("pl") else None)
    note = f"e-fold tau_rest={tau:.0f}+-{etau:.0f} d (z={z:.3f}), chi2 exp {chi:.1f} / pl " + \
           (f"{res['pl'][2]:.1f}" if res.get("pl") else "n/a") + f" ({dof} dof), {npost} post-peak points over {span:.0f} d"
    return R("N4b", "INFO", note, **m)


def _plot_tde(T, d, bt):
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 5)); tt = np.linspace(d.time.min() - 5, d.time.max() + 5, 300)
        for bnd, x in d.groupby("band"):
            sc = 10 ** (-0.4 * (x.zp.iloc[0] - 25))
            l = ax.errorbar(x.time, x.flux * sc, x.fluxerr * sc, fmt="o", ms=3, label=bnd)
            try: ax.plot(tt, bt["fm"].bandflux(bnd, tt, zp=25, zpsys=x.zpsys.iloc[0]), "-", c=l[0].get_color(), lw=1)
            except Exception: pass
        ax.set_title(f"{T['tag']}  {bt['model']} T={bt['T']:.0f} K tau={bt['tau']:.0f} d"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "lc", f"{T['tag']}_tde.png"), dpi=90); plt.close(fig)
    except Exception as e:
        log("   tde plot failed", e)


SF_POWER_FRAC = 0.05   # deviation 3: SF 'white' needs noise < 5% of host flux


def _sf_ratio(t, f, short, long_=100.0):
    dt = np.abs(t[:, None] - t[None, :]); df2 = (f[:, None] - f[None, :]) ** 2
    iu = np.triu_indices(len(t), 1); dt, df2 = dt[iu], df2[iu]
    sh, lo = df2[dt < short], df2[dt > long_]
    if len(sh) < 20 or len(lo) < 20: return np.nan, len(sh), len(lo)
    return float(np.sqrt(np.median(lo) / max(np.median(sh), 1e-30))), len(sh), len(lo)


def n5_sf(T, ctx):
    """Stochastic-baseline test (deviation 1 of NUCLEAR_PLAN.md): decisive only on data free of host-morphology
    systematics: ATLAS difference fluxes (baseline nights, lag < 3 d vs > 100 d, per band) and Gaia G quiet transits
    after removing a scan-angle harmonic model (needs the C2 transit table).  Raw Gaia G SF is reported, not used."""
    lc, alc = ctx.get("lc"), ctx.get("atlas")
    m, dec, notes = {}, [], []
    if lc is not None:
        g = lc[(lc.band == "g") & lc.quiet].sort_values("mjd")
        r, ns, nl = _sf_ratio(g.mjd.values, g.flux.values, 1.0)
        m["sf_gaia_raw"] = r; notes.append(f"Gaia G raw SF ratio {r:.2f} (not used: scan-angle systematics of extended hosts)")
        tf = os.path.join(OUT, "astrometry", f"transits_{T['tag']}.csv")
        if os.path.exists(tf) and len(g):
            A = pd.read_csv(tf).sort_values("mjd").reset_index(drop=True); j = np.searchsorted(A.mjd.values, g.mjd.values).clip(1, len(A) - 1) if len(A) > 1 else None
            if j is not None:
                jj = np.where(np.abs(A.mjd.values[j - 1] - g.mjd.values) < np.abs(A.mjd.values[j] - g.mjd.values), j - 1, j)
                ok = np.abs(A.mjd.values[jj] - g.mjd.values) < 0.02
                if ok.sum() >= 15:
                    ps = np.radians(A.psi.values[jj][ok]); y = g.flux.values[ok]
                    X = np.column_stack([np.ones(ok.sum())] + [fn(k * ps) for k in (2, 4) for fn in (np.cos, np.sin)])
                    c, *_ = np.linalg.lstsq(X, y, rcond=None)
                    r2, ns, nl = _sf_ratio(g.mjd.values[ok], y - X @ c, 1.0)
                    m["sf_gaia_psi"] = r2; notes.append(f"Gaia G scan-angle-corrected SF ratio {r2:.2f} ({ns}/{nl} pairs)")
                    if np.isfinite(r2): dec.append(r2)
    if alc is not None:
        for F in ("c", "o"):
            b = alc[alc.base & (alc.band == F)].sort_values("mjd")
            if len(b) < 10: continue
            r3, ns, nl = _sf_ratio(b.mjd.values, b.flux.values, 3.0)
            m[f"sf_atlas_{F}"] = r3; notes.append(f"ATLAS {F} SF ratio {r3:.2f} ({ns}/{nl} pairs)")
            if np.isfinite(r3): dec.append(r3)
    if not dec: return R("SF", "INCONCLUSIVE", "no systematics-free baseline SF: " + "; ".join(notes), **m)
    ratio = float(max(dec)); m["sf_ratio"] = ratio
    # deviation 3 (set before any of the 51 was run): a 'white' result counts only if the data had the power to see
    # AGN-level variability, i.e. per-point noise below SF_POWER_FRAC of the quiescent host flux; otherwise INCONCLUSIVE.
    if ratio <= 1.5:
        host_ujy = np.nan
        if lc is not None:
            gq = lc[(lc.band == "g") & lc.quiet].flux.values
            gq = gq[np.isfinite(gq) & (gq > 0)]
            if len(gq): host_ujy = 10 ** ((23.9 - (25.6874 - 2.5 * np.log10(np.median(gq)))) / 2.5)
        noise = []
        if alc is not None:
            for F in ("c", "o"):
                b = alc[alc.base & (alc.band == F)].flux.values
                b = b[np.isfinite(b)]
                if len(b) >= 10: noise.append(1.4826 * np.median(np.abs(b - np.median(b))))
        m["sf_host_ujy"] = host_ujy; m["sf_noise_ujy"] = min(noise) if noise else np.nan
        powered = bool(noise) and np.isfinite(host_ujy) and min(noise) < SF_POWER_FRAC * host_ujy
        if not powered and "sf_gaia_psi" not in m:
            return R("SF", "INCONCLUSIVE", f"SF ratio {ratio:.2f} looks white but the baseline noise "
                     f"({m['sf_noise_ujy']:.1f} uJy) is too large to detect AGN-level variability "
                     f"(< {SF_POWER_FRAC:.2f} x host {host_ujy:.1f} uJy needed): " + "; ".join(notes), **m)
    return R("SF", "FAIL" if ratio > 1.5 else "PASS", f"max SF(>100 d)/SF(short) = {ratio:.2f} "
             f"({'stochastic, AGN-like' if ratio > 1.5 else 'white'}): " + "; ".join(notes), **m)


# ------------------------------------------------------------------------------------------------ decision
def decide(o, N):
    get = lambda c: o.get(c, {}).get("outcome", "UNAVAILABLE")
    crit = {}
    a2, b2 = N["N2a"]["outcome"], N["N2b"]["outcome"]
    passes = "PASS" in (a2, b2); fails = "FAIL" in (a2, b2)
    crit["a"] = "PASS" if passes and not fails else ("FAIL" if fails and not passes else "INCONCLUSIVE")
    crit["b"] = N["N3"]["outcome"]
    crit["c"] = N["c"]["outcome"]
    V = []
    if get("C7") == "FAIL": V.append("C7 repeated activity")
    if N["SF"]["outcome"] == "FAIL": V.append(f"stochastic baseline (SF ratio {N['SF'].get('sf_ratio', 0):.2f})")
    if get("C7") == "PASS" and N["SF"]["outcome"] == "PASS": crit["d"] = "PASS"
    elif V: crit["d"] = "FAIL"
    else: crit["d"] = "INCONCLUSIVE"
    H = []
    c9 = o.get("C9", {})
    w12 = c9.get("W1_W2")
    if w12 is not None and w12 >= 0.8: H.append(f"AllWISE W1-W2={w12:.2f}")
    if c9.get("milliquas"): H.append(f"Milliquas ({c9['milliquas']})")
    nonote = str(c9.get("note", ""))
    if "spectral class QSO" in nonote: H.append("QSO spectrum")
    c14 = o.get("C14", {})
    if isinstance(c14.get("2RXS"), int) and c14["2RXS"] > 0: H.append(f"2RXS X-ray at {c14.get('2RXS_sep') or 0:.1f}\"")
    checked = ("W1_W2" in c9 or "no AllWISE source" in nonote) and ("no Milliquas match" in nonote or bool(c9.get("milliquas")))
    crit["e"] = "FAIL" if H else ("PASS" if checked else "INCONCLUSIVE")
    extras = []
    if get("C13") == "FAIL": extras.append("strong long NEOWISE mid-IR echo (common in TDEs and AGN flares)")
    elif get("C13") == "INCONCLUSIVE" and "excess" in str(o.get("C13", {}).get("note", "")): extras.append("weak NEOWISE mid-IR excess")
    if isinstance(c14.get("eRASS1"), int) and c14["eRASS1"] > 0:
        extras.append(f"eRASS1 X-ray source at {c14.get('eRASS1_sep') or 0:.1f}\" (eRASS1 Dec 2019-Jun 2020 = "
                      f"{(58900 - o['_T']['mjd_peak']) / 365.25:.1f} yr after the Gaia peak: late TDE X-rays or AGN)")
    if get("C5") == "NOTE": extras.append("radio: " + str(o["C5"].get("note", ""))[:120])
    crit["f"] = "; ".join(extras) or "none found"
    nuc = N["N1"]["outcome"]
    settle = []
    if nuc != "YES": settle.append("position: 2-D Gaia epoch astrometry (C2) or a sharper nucleus (HST / Legacy Survey) to show the flare is within ~0.1\" of the nucleus")
    if crit["a"] != "PASS": settle.append("colour/temperature: BP/RP or multi-band colours over >= 30 d, or the epoch XP spectra fit (N2b)")
    if crit["b"] != "PASS": settle.append("peak luminosity: a spectroscopic host redshift and a better-sampled peak")
    if crit["c"] != "PASS": settle.append("light-curve shape: denser sampling of the rise and of >= 60 d of decline")
    if crit["d"] != "PASS": settle.append("baseline: a longer quiet baseline (ZTF / ATLAS / later Gaia) to exclude repeated AGN flaring")
    if crit["e"] != "PASS": settle.append("host: AGN diagnostics (host spectrum emission-line ratios, WISE colours, pre-flare X-ray)")
    settle.append("classification spectrum (broad H/He II, blue continuum) or UV/X-ray data during the flare")
    # label, in the frozen order
    if N["N0"]["outcome"] != "PASS": lab = "insufficient data"
    elif nuc == "OFF": lab = "off-nuclear (see sncheck)"
    elif (len(V) >= 1 and len(H) >= 1) or len(V) >= 2: lab = "AGN flare"
    elif nuc != "YES": lab = "insufficient data"          # deviation 3: position unconstrained
    elif all(crit[k] == "PASS" for k in "abcde"): lab = "strong TDE candidate"
    elif (crit["a"] == "FAIL" or crit["c"] == "FAIL") and "PASS" not in (crit["a"], crit["c"]): lab = "nuclear, SN-consistent"
    else: lab = "ambiguous nuclear transient"
    why = (f"nuclear={nuc}; a={crit['a']} b={crit['b']} c={crit['c']} d={crit['d']} e={crit['e']}; "
           f"AGN host indicators: {', '.join(H) or 'none'}; variability: {', '.join(V) or 'none'}; extras: {crit['f']}")
    if lab == "insufficient data" and N["N0"]["outcome"] == "PASS":
        why = "position unconstrained (no C2/C10 nuclear or off-nuclear result) | " + why
    return lab, crit, H, V, why, settle


# ------------------------------------------------------------------------------------------------ driver
def _anon(T):
    """Private run: sncheck names some files by Gaia source_id; rename them to the anonymous tag before sealing/publishing."""
    if not PRIVATE: return
    sid = str(T["source_id"]); tag = T.get("tag") or f"p{int(T['idx']):04d}"
    for base, _, fs in os.walk(OUT):
        for f in fs:
            if sid in f: os.rename(os.path.join(base, f), os.path.join(base, f.replace(sid, tag)))


def run_object(T, atl, args):
    ctx, o, N = {}, {}, {}
    t0 = time.time(); budget = args.budget
    left = lambda: budget - (time.time() - t0)
    T["tag"] = T["tns_name"].replace(" ", "")
    log("=====", T["tag"])
    try:
        lc, host, hsc = S.gaia_lc(T); ctx["lc"] = lc
        lc.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_gaia.csv"), index=False)
        w = lc[(lc.band == "g") & (lc.mjd >= T["mjd_nondet"]) & (lc.mjd <= T["mjd_peak"] + 200)]
        if len(w) and w.dflux.max() > 0: ctx["m_peak_G"] = float(-2.5 * np.log10(w.dflux.max()) + S.ZP["g"])
        log("   gaia lc", len(lc))
    except Exception as e:
        log("   gaia_lc UNAVAILABLE", type(e).__name__, str(e)[:150])
    try:
        alc, note = S.atlas_lc(T, atl); ctx["atlas"] = alc
        if alc is not None: alc.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_atlas.csv"), index=False)
    except Exception as e:
        log("   atlas failed", type(e).__name__)
    if pd.notna(T.get("z")): ctx["hostz"] = (float(T["z"]), str(T.get("zsrc")))
    try: ctx["ebv"] = S.mw_ebv(T)
    except Exception as e: log("   E(B-V) unavailable")
    N["N0"] = n0_sufficiency(T, ctx)
    # import everything the background threads import lazily, before the first one starts (import-lock deadlock otherwise)
    import astropy.io.votable, astropy.table, astropy.cosmology, astropy.time, astropy.coordinates, astropy.units, zipfile  # noqa
    pub = SNPUB.get(T["tns_name"], {}) if not PRIVATE else {}
    if pub and pub.get("_sid") not in ("", None, str(T["source_id"])):     # published rows must belong to this Gaia source
        log("   published sncheck rows are for another source_id: ignored"); pub = {}
    # C2 (DataLink, slow under load) runs in the background from the start; C10 waits for it
    ASTRO.update(cache=args.astro_cache, seed=args.astro_seed, tag=T["tag"], used=None)
    c2box = {}
    def _c2():
        tt = time.time()
        try: c2box["r"] = S.c2_astrometry(T, ctx)
        except S.Unavailable as e: c2box["r"] = S.res("C2", "UNAVAILABLE", str(e)[:300])
        except Exception as e:
            if not PRIVATE: traceback.print_exc()
            c2box["r"] = S.res("C2", "UNAVAILABLE", f"code error {type(e).__name__}: {str(e)[:200]}")
        c2box["dt"] = time.time() - tt
    th2 = threading.Thread(target=_c2, daemon=True); th2.start()
    bg = {}
    def _c13():
        try: bg["r"] = S.c13_neowise(T, {})
        except S.Unavailable as e: bg["r"] = S.res("C13", "UNAVAILABLE", str(e)[:300])
        except Exception as e: bg["r"] = S.res("C13", "UNAVAILABLE", f"code error {type(e).__name__}: {str(e)[:200]}")
    th = threading.Thread(target=_c13, daemon=True); th.start()

    def run(name, fn, cap, optional=False):
        t = time.time(); lim = min(cap, left() - 30)
        if lim < 20:
            r = S.res(name, "UNAVAILABLE", f"skipped: per-object time budget ({budget} s) used up")
        else:
            try: r = S.with_timeout(lambda: fn(T, ctx), lim)
            except S.Unavailable as e: r = S.res(name, "UNAVAILABLE", str(e)[:300])
            except Exception as e:
                traceback.print_exc() if not PRIVATE else None
                r = S.res(name, "UNAVAILABLE", f"code error {type(e).__name__}: {str(e)[:200]}")
        log(f"   {name} {r.get('outcome')} ({time.time() - t:.0f}s)", "" if PRIVATE else str(r.get("note", ""))[:160])
        return _clean(r)

    xp = {}
    def _xp():
        tt = time.time()
        try: xp["r"] = n2b_xp(T, ctx, args.calib, args.xpdir)
        except Exception as e:
            if not PRIVATE: traceback.print_exc()
            xp["r"] = R("N2b", "UNAVAILABLE", f"{type(e).__name__}: {str(e)[:200]}")
        xp["dt"] = time.time() - tt
    thx = None
    for c, fn, cap in (("C15", S.c15_spectra, 120), ("C1", S.c1_spectra, 150), ("C4", S.c4_redshift, 180),
                       ("C11", S.c11_ps1det, 90), ("C3", S.c3_lcfit, 240), ("C7", S.c7_quiescence, 30),
                       ("C8", S.c8_colour, 30), ("C9", S.c9_agn, 120), ("C14", S.c14_xray, 90), ("C5", S.c5_radio, 90)):
        o[c] = run(c, fn, cap)
        if c == "C4":      # redshift fallback, then N2b (epoch XP, CPU-bound) beside the network checks
            zb = resolve_z(T, ctx, o, pub)
            log("   z", "none" if zb is None else ("set" if PRIVATE else f"{zb['z']:.4f} {zb['kind']} [{zb['src']}]"))
            thx = threading.Thread(target=_xp, daemon=True); thx.start()
    th2.join(max(5.0, left() - 60))
    o["C2"] = _clean(c2box.get("r") or S.res("C2", "UNAVAILABLE", "epoch astrometry still running at the per-object time budget"))
    if ASTRO["used"] and "note" in o["C2"]: o["C2"]["astrometry_source"] = ASTRO["used"]
    log(f"   C2 {o['C2']['outcome']} ({c2box.get('dt', 0):.0f}s, {ASTRO['used']})", "" if PRIVATE else o["C2"]["note"][:120])
    c2_reused = False
    if o["C2"]["outcome"] == "UNAVAILABLE" and "C2" in pub:
        o["C2"] = dict(pub["C2"], note="[reused from the published sncheck run; fresh fetch failed: " + o["C2"]["note"][:120]
                       + "] " + str(pub["C2"].get("note", "")), reused="sncheck"); c2_reused = True
        log("   C2 reused from published sncheck")
    o["C10"] = run("C10", S.c10_nucleus, 90)
    if c2_reused and "C10" in pub and o["C10"]["outcome"] not in ("PASS", "FAIL"):
        o["C10"] = dict(pub["C10"], note="[reused from the published sncheck run] " + str(pub["C10"].get("note", "")), reused="sncheck")
        log("   C10 reused from published sncheck")
    th.join(max(5.0, min(120.0, left() - 30)))
    o["C13"] = _clean(bg.get("r") or S.res("C13", "UNAVAILABLE", "IRSA NEOWISE query still running at the time budget"))
    log("   C13", o["C13"]["outcome"])
    N["N1"] = n1_position(o)
    for k, fn, cap in (("N2a", lambda T_, c_: n2a_colour(T_, c_), 120),
                       ("N4", lambda T_, c_: n4_shape(T_, c_, o), 240),
                       ("SF", lambda T_, c_: n5_sf(T_, c_), 30)):
        tt = time.time(); lim = min(cap, left() - 10)
        try:
            if lim < 15: raise S.Unavailable(f"skipped: per-object time budget ({budget} s) used up")
            r = S.with_timeout(lambda: fn(T, ctx), lim)
        except Exception as e:
            if not PRIVATE and not isinstance(e, S.Unavailable): traceback.print_exc()
            r = R(k, "UNAVAILABLE", f"{type(e).__name__}: {str(e)[:200]}")
            if k == "N4": r = {"N4a": R("N4a", "UNAVAILABLE", r["note"]), "N4b": R("N4b", "UNAVAILABLE", r["note"]),
                               "c": R("c", "INCONCLUSIVE", r["note"])}
        if k == "N4": N.update(r)
        else: N[k] = r
        log(f"   {k} done ({time.time() - tt:.0f}s)")
    if thx is not None: thx.join(max(5.0, left()))
    N["N2b"] = xp.get("r") or R("N2b", "UNAVAILABLE", f"epoch XP fit still running at the per-object time budget ({budget} s)")
    log(f"   N2b {N['N2b']['outcome']} ({xp.get('dt', 0):.0f}s)")
    N["N3"] = n3_lum(o, ctx)
    o["_T"] = T
    lab, crit, H, V, why, settle = decide(o, N)
    o.pop("_T")
    rec = dict(tns_name=T["tns_name"], tag=T["tag"], label=lab, why=why, criteria=crit, agn_host=H, agn_var=V,
               settle=settle, tests=N, checks=o, runtime_s=round(time.time() - t0, 1),
               plan="archsn/NUCLEAR_PLAN.md")
    if not PRIVATE: rec.update(source_id=T["source_id"], ra=T["ra"], dec=T["dec"], mjd_peak=T["mjd_peak"])
    rec = _clean(rec)
    _anon(T)
    json.dump(rec, open(os.path.join(OUT, f"{T['tag']}.json"), "w"), indent=1)
    log("   LABEL", lab if not PRIVATE else "written")
    return rec


def flat(rec):
    N, o, c = rec["tests"], rec["checks"], rec["criteria"]
    g = lambda d, k: (d or {}).get(k)
    return dict(tns_name=rec["tns_name"], source_id=rec.get("source_id", ""), label=rec["label"],
                nuclear=g(N.get("N1"), "outcome"), a_colour=c.get("a"), b_lum=c.get("b"), c_shape=c.get("c"),
                d_baseline=c.get("d"), e_host=c.get("e"),
                C2=g(o.get("C2"), "outcome"), C2_sep_mas=g(o.get("C2"), "sep_mas"), C2_sig_major_mas=g(o.get("C2"), "sig_major_mas"),
                C10=g(o.get("C10"), "outcome"), C10_off_arcsec=g(o.get("C10"), "offset_arcsec"), C10_err=g(o.get("C10"), "offset_err_arcsec"),
                C10_sig=g(o.get("C10"), "offset_sig"),
                N2a=g(N.get("N2a"), "outcome"), BP_RP=g(N.get("N2a"), "mean_colour"), T_col=g(N.get("N2a"), "T_col"),
                colour_slope_100d=g(N.get("N2a"), "slope_mag_per_100d"), colour_slope_err=g(N.get("N2a"), "slope_err"),
                N2b=g(N.get("N2b"), "outcome"), XP_snr=g(N.get("N2b"), "snr"), XP_dchi2_sn_minus_hot=g(N.get("N2b"), "dchi2_sn_minus_hot"),
                XP_T_bb=g(N.get("N2b"), "T_bb_best"),
                M_peak_G=g(N.get("N3"), "M_peak_G"), z=g(N.get("N3"), "z"), z_kind=g(N.get("N3"), "z_kind"),
                dchi2_sn_minus_tde=g(N.get("N4a"), "delta_chi2_sn_minus_tde"), tde_law=g(N.get("N4a"), "tde_law"),
                tde_tau_rest=g(N.get("N4a"), "tde_tau_rest"), tde_T=g(N.get("N4a"), "tde_T"),
                decline_tau_rest=g(N.get("N4b"), "tau_rest"), decline_tau_err=g(N.get("N4b"), "tau_rest_err"),
                C3=g(o.get("C3"), "outcome"), C7=g(o.get("C7"), "outcome"), SF_ratio=g(N.get("SF"), "sf_ratio"),
                C9=g(o.get("C9"), "outcome"), W1_W2=g(o.get("C9"), "W1_W2"), C13=g(o.get("C13"), "outcome"),
                C14=g(o.get("C14"), "outcome"), agn_host="; ".join(rec["agn_host"]), agn_var="; ".join(rec["agn_var"]),
                extras=c.get("f"), settle=" | ".join(rec["settle"]), runtime_s=rec.get("runtime_s"))


def write_summary(recs, outdir):
    recs = sorted(recs, key=lambda r: (LABELS.index(r["label"]) if r["label"] in LABELS else 9, r["tns_name"]))
    F = pd.DataFrame([flat(r) for r in recs]); F.to_csv(os.path.join(outdir, "summary.csv"), index=False)
    fmt = lambda v, f="{:.2f}": "-" if v is None or (isinstance(v, float) and not np.isfinite(v)) else (f.format(v) if isinstance(v, (int, float)) else str(v))
    L = ["# Nuclear-transient (TDE / AGN flare) classification of the channel-21 Gaia DR4 archival transients", "",
         f"Run {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}.  Rules pre-registered in archsn/NUCLEAR_PLAN.md; "
         "code archsn/nuclearcheck.py (reuses sncheck.py C1-C15).  UNAVAILABLE = lookup failed, never a negative result.  "
         "No object is called 'not a TDE' for lack of data.  Labels are photometric; a classification needs a spectrum.", "",
         "Criteria: a = hot, nearly constant colour (Gaia BP-RP of the transient and/or epoch XP blackbody); b = peak M_G "
         "-18 to -22; c = TDE model beats SN templates with a slow decline; d = single event, quiet non-stochastic baseline; "
         "e = no host AGN indicator.", "",
         "| label | n |", "|---|---|"]
    for lab in LABELS: L.append(f"| {lab} | {sum(r['label'] == lab for r in recs)} |")
    L += ["", "| object | label | nuclear | a | b | c | d | e | BP-RP / T_col | colour slope (mag/100 d) | XP dchi2 SN-hot / T_bb | M_G | dchi2 SN-TDE / tau_rest | C2 shift (mas) | C10 offset (\") | AGN indicators |",
          "|" + "---|" * 16]
    for r, f in zip(recs, F.to_dict("records")):
        L.append(f"| {f['tns_name']} | {f['label']} | {f['nuclear']} | {f['a_colour']} | {f['b_lum']} | {f['c_shape']} | "
                 f"{f['d_baseline']} | {f['e_host']} | {fmt(f['BP_RP'])} / {fmt(f['T_col'], '{:.0f}')} | "
                 f"{fmt(f['colour_slope_100d'])}+-{fmt(f['colour_slope_err'])} | {fmt(f['XP_dchi2_sn_minus_hot'], '{:.1f}')} / {fmt(f['XP_T_bb'], '{:.0f}')} | "
                 f"{fmt(f['M_peak_G'])} | {fmt(f['dchi2_sn_minus_tde'], '{:.1f}')} / {fmt(f['tde_tau_rest'], '{:.0f}')} | "
                 f"{fmt(f['C2_sep_mas'], '{:.1f}')}+-{fmt(f['C2_sig_major_mas'], '{:.1f}')} | {fmt(f['C10_off_arcsec'], '{:.3f}')}+-{fmt(f['C10_err'], '{:.3f}')} | "
                 f"{(f['agn_host'] + ' ' + f['agn_var']).strip() or '-'} |")
    L += ["", "## Details", ""]
    for r in recs:
        L.append(f"### {r['tns_name']}: {r['label']}")
        L.append(f"- {r['why']}")
        for k in ("N0", "N1", "N2a", "N2b", "N3", "N4a", "N4b", "c", "SF"):
            x = r["tests"].get(k)
            if x: L.append(f"- **{k} {x.get('outcome')}**: {x.get('note', '')}")
        for k in ("C2", "C3", "C4", "C7", "C9", "C10", "C13", "C14"):
            x = r["checks"].get(k)
            if x: L.append(f"- {k} {x.get('outcome')}: {str(x.get('note', ''))[:300]}")
        L.append("- would settle it: " + "; ".join(r["settle"]))
        L.append("")
    open(os.path.join(outdir, "SUMMARY.md"), "w").write("\n".join(L) + "\n")


def main():
    global OUT, LOGF
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", nargs="?")
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--index", type=int, default=None)
    ap.add_argument("--targets", default=os.path.join(HERE, "specz_targets.csv"))
    ap.add_argument("--calib", default=None)
    ap.add_argument("--xpdir", default=None)
    ap.add_argument("--budget", type=float, default=1200.0)
    ap.add_argument("--astro-cache", default=None, help="dir of raw DataLink epoch astrometry files (read and filled)")
    ap.add_argument("--astro-seed", default=None, help="dir searched for published transits_<tag>.csv tables")
    ap.add_argument("--sncheck", default=None, help="published sncheck dir (checks.csv, summary.csv) for fallbacks")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--merge", nargs="+", default=None)
    a = ap.parse_args()
    if a.merge:
        out = a.merge[0]; os.makedirs(out, exist_ok=True); recs = []
        import glob
        for d in a.merge[1:]:
            for f in sorted(glob.glob(os.path.join(d, "**", "*.json"), recursive=True)):
                try:
                    r = json.load(open(f))
                    if isinstance(r, dict) and "label" in r and "tests" in r: recs.append(r)
                except Exception: pass
        seen = {}
        for r in recs: seen[r["tns_name"]] = r
        write_summary(list(seen.values()), out); print("merged", len(seen)); return
    D = load_targets(a.targets)
    if a.list:
        print(json.dumps([int(i) for i in D.idx] if PRIVATE else list(D.tns_name))); return
    if not a.outdir: ap.error("OUTDIR required")
    OUT = a.outdir; S.OUT = OUT; S.log = log
    global SNPUB
    if not PRIVATE: SNPUB = load_sncheck(a.sncheck)
    for d in ("spectra", "astrometry", "lc", "hostz"): os.makedirs(os.path.join(OUT, d), exist_ok=True)
    LOGF = open(os.path.join(OUT, "log.txt"), "a")
    if a.index is not None: sel = D[D.idx == a.index]
    elif a.only: sel = D[D.tns_name.isin([x.strip() for x in a.only if x.strip()])]
    else: sel = D
    atl = S.atlas_files() if not PRIVATE else S.atlas_files()
    recs = []
    for _, x in sel.iterrows():
        T = x.to_dict()
        if not (pd.notna(T.get("ra")) and pd.notna(T.get("dec"))):
            try: T["ra"], T["dec"] = gaia_radec(T["source_id"])
            except Exception as e: log("position unavailable"); continue
        for k in ("ra", "dec", "mjd_nondet", "mjd_disc", "mjd_peak"): T[k] = float(T[k])
        try: recs.append(run_object(T, atl, a))
        except Exception as e:
            log("object failed", type(e).__name__); traceback.print_exc() if not PRIVATE else None
            _anon(T)
        write_summary(recs, OUT)
    log("DONE", len(recs))


if __name__ == "__main__":
    main()
