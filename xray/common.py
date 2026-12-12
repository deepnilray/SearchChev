"""Shared helpers for the eRASS1 compact-binary search: catalogue reading, frozen selection, matching, LC analysis."""
import io, math, os, re, time, tarfile
import numpy as np, pandas as pd, requests

CAT_URL = "https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/SalvatoM_DR1/Salvato_etal2025_DR1_GDR3.colfits.tgz"
NUM = ["RA", "DEC", "LII", "BII", "POS_ERR", "EXT", "EXT_LIKE", "DET_LIKE_0", "ML_FLUX_1", "ML_FLUX_ERR_1", "ML_RATE_1", "ML_CTS_1",
       "GDR3_source_id_1", "GDR3_RA_1", "GDR3_DEC_1", "NWAY_Separation_GDR3_ERO", "NWAY_p_any", "NWAY_p_i", "NWAY_match_flag",
       "GDR3_parallax", "GDR3_parallax_error", "GDR3_pmra_in", "GDR3_pmra_error", "GDR3_pmdec", "GDR3_pmdec_error", "GDR3_ruwe",
       "GDR3_phot_g_mean_mag", "GDR3_phot_bp_mean_mag", "GDR3_phot_rp_mean_mag", "GDR3_bp_rp", "GDR3_phot_g_n_obs",
       "GDR3_PQSO", "GDR3_PGal", "GDR3_PSS", "zspec_compilation", "Hamstar_p_stellar", "GDR3_ra_2020", "GDR3_dec_2020"]
BOOL = ["clean", "bestCTP", "exgal", "AGN", "HECATE", "FLAG_OPT", "GDR3_duplicated_source", "Hamstar_coronal"]

# ---- frozen thresholds (see FROZEN.md; changing any value after the full run starts invalidates the run) ----
F = dict(DET_LIKE_MIN=8.0, P_ANY_MIN=0.3, P_I_MIN=0.5, PQSO_MAX=0.5, PGAL_MAX=0.5, PLX_SNR_MIN=3.0, PM_SNR_MIN=5.0,
         BELOW_MS_MIN=1.0, MG_MAX=14.5, FXFO_MIN=-0.5, LX_MIN=3e30, BLUE_BPRP=0.45, NOPLX_G_MAX=21.0, STAR_PLX_SNR=5.0, STAR_G_MAX=20.0)


def read_catalog(path):
    from astropy.io import fits
    h = fits.open(path, memmap=True); d = h[1].data
    out = {c: np.asarray(d[c]).ravel() for c in NUM + BOOL if c in d.columns.names}
    out = {c: (v.astype(v.dtype.newbyteorder("=")) if v.dtype.kind in "iufb" else v) for c, v in out.items()}
    out["IAUNAME"] = np.asarray(d["IAUNAME"]).ravel()
    return pd.DataFrame(out)


def ms_locus(bp_rp):
    """Approximate Gaia main-sequence absolute G magnitude as function of BP-RP (dwarfs, 0.3 < c < 2.8)."""
    c = np.clip(bp_rp, 0.3, 2.8)
    return 3.9 + 4.2 * (c - 0.5)


def derive(df):
    d = df.copy()
    plx, e = d.GDR3_parallax.values, d.GDR3_parallax_error.values
    d["plx_snr"] = plx / e
    good = (plx > 0) & (d.plx_snr >= F["PLX_SNR_MIN"])
    d["dist_pc"] = np.where(good, 1000.0 / np.where(plx > 0, plx, np.nan), np.nan)
    d["MG"] = d.GDR3_phot_g_mean_mag + 5 * np.log10(np.where(good, plx, np.nan)) - 10
    d["log_fxfo"] = np.log10(d.ML_FLUX_1.clip(lower=1e-20)) + d.GDR3_phot_g_mean_mag / 2.5 + 5.37
    d["log_lx"] = np.log10(4 * np.pi * (d.dist_pc * 3.0857e18) ** 2 * d.ML_FLUX_1.clip(lower=1e-20))
    d["below_ms"] = d.MG - ms_locus(d.GDR3_bp_rp.values)
    pm = np.hypot(d.GDR3_pmra_in / d.GDR3_pmra_error, d.GDR3_pmdec / d.GDR3_pmdec_error)
    d["pm_snr"] = pm
    return d


def base_mask(d):
    """Reliable point-like X-ray source with a reliable Gaia DR3 counterpart that is not an AGN/galaxy."""
    m = d.clean & d.bestCTP & (d.DET_LIKE_0 >= F["DET_LIKE_MIN"]) & (d.GDR3_source_id_1 > 0)
    m &= (d.NWAY_p_any >= F["P_ANY_MIN"]) & (d.NWAY_p_i >= F["P_I_MIN"]) & (d.NWAY_match_flag == 1)
    star = (d.plx_snr >= F["STAR_PLX_SNR"]) & (d.GDR3_phot_g_mean_mag <= F["STAR_G_MAX"])   # a significant parallax overrides the AGN/QSO/galaxy flags
    qso = d.AGN | d.exgal | d.HECATE | (d.GDR3_PQSO >= F["PQSO_MAX"]) | (d.GDR3_PGal >= F["PGAL_MAX"]) | d.zspec_compilation.notna()
    m &= ~d.FLAG_OPT & (~qso | star)
    m &= d.LII >= 180   # eROSITA-DE western Galactic hemisphere
    return m


def select(d):
    """Return frame with boolean criteria W (below main sequence / WD side), X (X-ray bright for an optical star), B (blue, no parallax)."""
    d = derive(d); b = base_mask(d)
    d["crit_W"] = b & (d.below_ms >= F["BELOW_MS_MIN"]) & (d.MG <= F["MG_MAX"])
    d["crit_X"] = b & (d.log_fxfo >= F["FXFO_MIN"]) & (d.log_lx >= np.log10(F["LX_MIN"])) & d.MG.notna()
    noplx = b & ~(d.plx_snr >= F["PLX_SNR_MIN"]) & (d.pm_snr >= F["PM_SNR_MIN"])
    d["crit_B"] = noplx & (d.GDR3_bp_rp <= F["BLUE_BPRP"]) & (d.GDR3_phot_g_mean_mag <= F["NOPLX_G_MAX"])
    d["selected"] = d.crit_W | d.crit_X | d.crit_B
    return d


# ---------------- period finding ----------------
def ls_period(t, y, dy, fmin=0.5, fmax=100.0, oversample=5):
    """Lomb-Scargle on a fine grid. Returns best frequency, power, FAP (Baluev) and the top 3 peak freqs."""
    from astropy.timeseries import LombScargle
    T = t.max() - t.min()
    df = 1.0 / (oversample * T)
    f = np.arange(fmin, fmax, df)
    ls = LombScargle(t, y, dy)
    p = ls.power(f, method="fast")
    i = int(np.argmax(p))
    fap = float(ls.false_alarm_probability(p[i], method="baluev", minimum_frequency=fmin, maximum_frequency=fmax))
    order = np.argsort(p)[::-1]; peaks = []
    for j in order:
        if all(abs(f[j] - q) > 5 * df * oversample for q in peaks):
            peaks.append(float(f[j]))
        if len(peaks) >= 3: break
    return float(f[i]), float(p[i]), fap, peaks


import sys as _sys
_sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lunar_alias import lunar_class, lunar_verdict, GAIA_MJD_OFFSET   # deviations 1-2 (FROZEN.md)


def is_alias(f):
    """Within 0.01 c/d of an integer (one-day ground-based alias), or a hard lunar window (deviations 1-2)."""
    return (abs(f - round(f)) < 0.01 and round(f) >= 1) or (f > 0 and lunar_class(1 / f) == "HARD")


def period_match(p_found, p_true, tol=0.01):
    """True if found period equals true period at x0.5, x1 or x2 within tol."""
    if not (p_found and p_true) or not np.isfinite(p_found) or not np.isfinite(p_true): return False
    return any(abs(p_found / (p_true * k) - 1) < tol for k in (0.5, 1, 2))


def nightly(t, y, e):
    k = np.floor(t - 0.3).astype(int)  # nightly bins
    df = pd.DataFrame(dict(k=k, t=t, y=y)).groupby("k").agg(t=("t", "mean"), y=("y", "median"), n=("y", "size"))
    return df.t.values, df.y.values


def lc_metrics(t, y, e, fmin=0.5, fmax=100.0, mjd_offset=0.0):
    """Variability metrics of one (single-band) light curve. Time in days, mag.  t + mjd_offset is MJD or JD (ZTF via
    ztfbatch is JD, converted inside lunar_alias; Gaia epochs need GAIA_MJD_OFFSET); used only by the lunar-phase test."""
    t, y, e = map(np.asarray, (t, y, e)); ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0)
    t, y, e = t[ok], y[ok], e[ok]
    r = dict(n=len(t))
    if len(t) < 30: return r
    med = np.median(y)
    # sigma-clip single-point glitches above a very wide limit relative to MAD, but keep one-sided brightening (outbursts)
    mad = 1.4826 * np.median(np.abs(y - med)) + 1e-3
    r.update(med=float(med), mad=float(mad), p5=float(np.percentile(y, 5)), p95=float(np.percentile(y, 95)),
             amp9095=float(np.percentile(y, 95) - np.percentile(y, 5)), med_err=float(np.median(e)),
             chi2r=float(np.mean(((y - med) / e) ** 2)), n_bright=int(np.sum((y < med - 1.0) & (e < 0.2))), bright_amp=float(med - np.percentile(y, 1)), fade_amp=float(np.percentile(y, 99) - med))
    # periodogram
    f, pw, fap, pk = ls_period(t, y, e, fmin, fmax)
    lun = lunar_verdict(1 / f, t + mjd_offset, y, e)[0] if f > 0 else ""   # deviation 2: failed lunar harmonics count as aliases
    r.update(f_best=f, period_d=1 / f, ls_power=pw, ls_fap=fap, alias=bool(is_alias(f) or lun == "LUNAR_HARMONIC_REJECTED"),
             lunar=lun, peaks=";".join(f"{q:.5f}" for q in pk))
    # fold at best period and 2x: eclipse metric (narrow dip relative to scatter)
    best = 0.0
    for P in (1 / f, 2 / f):
        b = np.floor(((t / P) % 1.0) * 25).astype(int)
        m = np.array([np.median(y[b == k]) if (b == k).sum() >= 2 else np.nan for k in range(25)])
        if np.isfinite(m).sum() < 20: continue
        dip = np.nanmax(m) - np.nanpercentile(m, 50)      # larger mag = fainter
        if np.sum(m > np.nanpercentile(m, 50) + 0.5 * dip) <= 5: best = max(best, float(dip))
    r["eclipse_depth"] = best
    # flickering: residual scatter on short timescales vs errors (pairs within 0.03 d)
    o = np.argsort(t); ts, ys, es = t[o], y[o], e[o]
    close = np.where(np.diff(ts) < 0.03)[0]
    if len(close) >= 20:
        dd = (ys[close + 1] - ys[close]) / np.hypot(es[close + 1], es[close])
        r["flicker_ratio"] = float(1.4826 * np.median(np.abs(dd - np.median(dd))))
    # nightly states
    tn, yn = nightly(t, y, e)
    if len(yn) >= 20:
        s = pd.Series(yn); sk, ku = s.skew(), s.kurt()
        r.update(n_nights=len(yn), state_amp=float(np.percentile(yn, 90) - np.percentile(yn, 10)), bimod=float((sk ** 2 + 1) / (ku + 3.0 + 1e-9)))
    return r


def lc_flags(r, kind="ztf"):
    """Frozen flag logic for light-curve evidence (thresholds in FROZEN.md)."""
    fl = []
    if r.get("n", 0) < 50: return ["too_few_points"]
    fap_max, pw_min = (1e-8, 0.2) if kind == "ztf" else (1e-10, 0.3)
    per = (r.get("ls_fap", 1) < fap_max and r.get("ls_power", 0) >= pw_min and r.get("amp9095", 0) > 0.05 and not r.get("alias", False))
    if per: fl.append("periodic")
    if r.get("n_bright", 0) >= 3 and r.get("bright_amp", 0) > 1.0 and r.get("fade_amp", 0) < 0.5 * r.get("bright_amp", 0): fl.append("outburst")
    if r.get("n_nights", 0) >= 30 and r.get("state_amp", 0) > 1.0 and r.get("bimod", 0) > 0.6: fl.append("high_low_state")
    if per and r.get("eclipse_depth", 0) > max(0.3, 5 * r.get("med_err", 1)): fl.append("eclipse")
    if r.get("flicker_ratio", 0) > 1.8 and r.get("med_err", 1) < 0.1: fl.append("flicker")
    return fl


def verdict_from_evidence(n_hit_catalogues, service_failed, any_period_match):
    """After-check verdict: KNOWN if any prior-art hit; UNVERIFIED if a service failed and nothing found; else NEW."""
    if n_hit_catalogues > 0 or any_period_match: return "KNOWN"
    if service_failed: return "UNVERIFIED"
    return "NEW"


def xmatch(ra1, dec1, ra2, dec2, rad_arcsec):
    """Nearest neighbour of (ra1,dec1) in (ra2,dec2). Returns index, sep arcsec (inf when beyond rad)."""
    from scipy.spatial import cKDTree
    def xyz(r, d):
        r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
    tr = cKDTree(xyz(np.asarray(ra2), np.asarray(dec2)))
    dist, idx = tr.query(xyz(np.asarray(ra1), np.asarray(dec1)), distance_upper_bound=2 * math.sin(math.radians(rad_arcsec / 3600) / 2))
    sep = np.where(np.isfinite(dist), 2 * np.degrees(np.arcsin(np.minimum(dist, 2) / 2)) * 3600, np.inf)
    return idx, sep


def retry(fn, n=5, wait=20):
    for k in range(n):
        try: return fn()
        except Exception as ex:
            print("retry", k, str(ex)[:200], flush=True); time.sleep(wait * (k + 1))
    return None
