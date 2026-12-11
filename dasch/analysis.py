"""Core analysis for the DASCH century-scale variability search. All thresholds are frozen in FROZEN.md."""
import numpy as np
from scipy.stats import theilslopes
from dasch_series import SERIES, SeriesKind

# --- frozen constants (mirrored in FROZEN.md; test_core.py checks they have not drifted) -------------------
AFLAG_BAD = ((1 << 6) | (1 << 7) | (1 << 8) | (1 << 9) | (1 << 10) | (1 << 11) | (1 << 12) | (1 << 13) | (1 << 15)
             | (1 << 20) | (1 << 21) | (1 << 22) | (1 << 24))   # high bkg, bad plate, multi-exposure, uncertain date, large rms, near limit, blends, wedge
BFLAG_BAD = ((1 << 1) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5) | (1 << 6) | (1 << 7) | (1 << 10) | (1 << 20) | (1 << 29))
LIMMAG_MARGIN = 0.5      # reject detections within 0.5 mag of the local limiting magnitude
MAX_ELLIPT = 0.6         # trailed images
MIN_CLEAN = 60           # minimum clean detections
MIN_SERIES_PTS = 10      # a series "counts" with >= 10 clean points
EP_MIN_RUN = 4           # consecutive plates in an episode
EP_MIN_OFF = 0.5         # mag off the median
Z_CAND = 5.0             # sigma against same-magnitude field comparison stars
TREND_MIN_CHANGE = 0.3   # mag, total change across the data span (TREND_METHOD "binned" only)
TREND_METHOD = "w_t_rate_jk"  # v2 (FROZEN.md): chosen by the pre-registered rule in LOG.md from the 11 Dec injection test; "binned" was v1
TREND_MIN_RATE = 0.2     # mag per century, physical floor for the v2 methods (the injection amplitude unit)
TREND_T_MIN = 3.0        # |slope / cluster-robust error| for the v2 methods
JK_T_MIN = 3.0           # every leave-one-series-out refit keeps the sign with |t| >= JK_T_MIN (jackknife support)
TREND_CLUSTER_YR = 2.0   # width of the time clusters in the cluster-robust slope error
HUBER_C = 2.0            # Huber tuning (units of the robust scale of the normalised residuals)
DEFAULT_SIG = 0.15       # point noise when the (series, mag bin) floor is unknown
LEVEL_MIN_DIFF = 0.4     # mag, 1980s level vs modern
AMP_MIN = 0.5            # mag, p95-p5 amplitude for AMPLITUDE class
MIN_SERIES_SUPPORT = 2
BIN_EDGES = np.arange(8.0, 17.01, 0.5)   # bins in the star's median DASCH (blue photographic) magnitude
Y0 = 2451544.5


def jd2yr(jd):
    return 2000.0 + (np.asarray(jd, float) - Y0) / 365.25


def series_ok(s):
    info = SERIES.get(s)       # series absent from the daschlab table (e.g. rh, rl, ro) are kept
    return info is None or info.kind != SeriesKind.METEOR


def clean_lightcurve(lc):
    """Apply the standard rejections; returns dict of cleaned arrays (t in years, m, e, series, plate)."""
    m = lc["magcal_magdep"]
    det = ~((lc["gsc_bin_index"] == 0) & (lc["sextractor_number"] == 0)) & np.isfinite(m)
    af = np.nan_to_num(lc["aflags"], nan=0).astype(np.int64)
    bf = np.nan_to_num(lc["bflags"], nan=0).astype(np.int64)
    ok = det & ((af & AFLAG_BAD) == 0) & ((bf & BFLAG_BAD) == 0)
    ok &= np.nan_to_num(lc["reject_flag"], nan=0) == 0
    ok &= m < (lc["limiting_mag_local"] - LIMMAG_MARGIN)
    ok &= ~(np.nan_to_num(lc["ellipticity"], nan=0) > MAX_ELLIPT)
    ok &= np.array([series_ok(s) for s in lc["series"]], bool) if len(m) else ok
    ok &= (m > 3) & (m < 22)
    t = jd2yr(lc["date_jd"])
    ok &= (t > 1875) & (t < 1995)
    idx = np.where(ok)[0]
    idx = idx[np.argsort(t[idx], kind="stable")]
    e = lc["magcal_magdep_rms"][idx]
    plate = np.array([f"{s}{int(p)}.{int(a)}.{int(b)}" for s, p, a, b in
                      zip(lc["series"][idx], lc["plate_number"][idx], lc["mosaic_number"][idx], lc["solution_number"][idx])])
    # one detection per plate: keep the one nearest the plate median later; here drop exact duplicates by plate key
    _, first = np.unique(plate, return_index=True)
    keep = np.sort(first)
    idx = idx[keep]; plate = plate[keep]
    return dict(t=t[idx], m=m[idx].astype(float), e=np.where(np.isfinite(e[keep]), e[keep], np.nan),
                series=lc["series"][idx], plate=plate)


def mad_sigma(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 3: return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def mag_group(g):
    return 0 if g < 12.0 else (1 if g < 13.5 else 2)


def plate_offsets(stars, min_stars=6):
    """Differential plate zero-points: median residual (point - star median) over stars on each (plate, mag group).
    Removes plate-wide systematics before any variability statistic is formed. Two iterations (offsets accumulate)."""
    for st in stars:
        st["med0"] = np.median(st["m"]); st["grp"] = mag_group(st["med0"])
        st["m_c"] = st["m"].copy(); st["r"] = st["m_c"] - np.median(st["m_c"])
    total = {}
    for it in range(2):
        acc = {}
        for st in stars:
            for p, r in zip(st["plate"], st["r"]):
                acc.setdefault((p, st["grp"]), []).append(r)
        for k, v in acc.items():
            if len(v) >= min_stars: total[k] = total.get(k, 0.0) + float(np.median(v))
        for st in stars:
            adj = np.array([total.get((p, st["grp"]), 0.0) for p in st["plate"]])
            st["m_c"] = st["m"] - adj
            st["r"] = st["m_c"] - np.median(st["m_c"])
    return total


def binned_trend(t, r, width=2.0, min_pts=3):
    """Robust long-term trend: Theil-Sen slope through (time-bin median) points. Returns slope mag/yr, err, n_bins, bin t, bin m."""
    if len(t) < 10: return np.nan, np.nan, 0
    edges = np.arange(np.floor(t.min()), t.max() + width, width)
    bi = np.digitize(t, edges)
    bt, bm = [], []
    for b in np.unique(bi):
        s = bi == b
        if s.sum() >= min_pts:
            bt.append(np.median(t[s])); bm.append(np.median(r[s]))
    if len(bt) < 4: return np.nan, np.nan, len(bt)
    sl, ic, lo, hi = theilslopes(bm, bt, 0.90)
    return sl, (hi - lo) / (2 * 1.645), len(bt)


def point_sigma(ser, b, sig_tab):
    return np.array([sig_tab.get((x, b), DEFAULT_SIG) for x in ser], float)


def weighted_trend(t, r, sig, cluster_yr=TREND_CLUSTER_YR, c=HUBER_C, iters=8):
    """Noise-weighted robust straight line through ALL clean points (no binning, so sparse late plates keep their lever arm).
    Weights 1/sigma^2 from the comparison-star noise floor; Huber down-weighting of outliers (IRLS). The slope error is
    cluster-robust with clusters = time bins of cluster_yr, so plate-epoch systematics shared by nearby plates widen it.
    Returns slope (mag/yr), error (mag/yr), t = slope/error."""
    t = np.asarray(t, float); r = np.asarray(r, float); sig = np.asarray(sig, float)
    if len(t) < 10 or t.max() - t.min() < 5: return np.nan, np.nan, np.nan
    w0 = 1.0 / sig ** 2; w = w0.copy(); b = a = 0.0
    for _ in range(iters):
        W = w.sum(); tm = (w * t).sum() / W; x = t - tm
        sxx = (w * x * x).sum()
        if not sxx > 0: return np.nan, np.nan, np.nan
        b = (w * x * r).sum() / sxx; a = (w * r).sum() / W
        u = (r - a - b * x) / sig
        sc = max(mad_sigma(u), 1e-6)
        k = np.abs(u) / (c * sc)
        w = w0 * np.where(k > 1.0, 1.0 / np.maximum(k, 1e-12), 1.0)
    W = w.sum(); tm = (w * t).sum() / W; x = t - tm; sxx = (w * x * x).sum()
    if not sxx > 0: return np.nan, np.nan, np.nan
    b = (w * x * r).sum() / sxx; a = (w * r).sum() / W
    e = r - a - b * x
    cl = np.floor((t - t.min()) / cluster_yr).astype(int)
    sc = np.bincount(cl, weights=w * x * e)
    G = int((sc != 0).sum())
    if G < 3: return b, np.nan, np.nan
    var = (sc ** 2).sum() / sxx ** 2 * G / (G - 1)          # small-sample correction
    err = float(np.sqrt(var)) if var > 0 else np.nan
    return float(b), err, (float(b / err) if err and np.isfinite(err) and err > 0 else np.nan)


def jackknife_series(t, r, ser, sig, sl):
    """Leave-one-series-out: refit without each series that has >= MIN_SERIES_PTS points. Returns (n refits, n that keep
    the sign of sl with |t| >= JK_T_MIN, min signed t in the direction of sl)."""
    n = ok = 0; tmin = np.inf
    if not np.isfinite(sl) or sl == 0: return 0, 0, np.nan
    for s in np.unique(ser):
        k = ser == s
        if k.sum() < MIN_SERIES_PTS: continue
        n += 1
        b, e, tt = weighted_trend(t[~k], r[~k], sig[~k])
        ts = tt * np.sign(sl) if np.isfinite(tt) else -np.inf
        tmin = min(tmin, ts)
        ok += bool(ts >= JK_T_MIN)
    return n, ok, (tmin if n else np.nan)


def weighted_series_support(t, r, ser, sig, sl, tm):
    """As series_support (trend part) but with the weighted fit inside each series: series spanning >= 15 yr support the
    trend if their own slope has the same sign at > 2 sigma; shorter series if their median level sits > 2.5 sigma off
    in the direction the global slope predicts for their epoch."""
    sup = 0
    if not np.isfinite(sl): return 0
    for s in np.unique(ser):
        k = ser == s
        if k.sum() < MIN_SERIES_PTS: continue
        span = t[k].max() - t[k].min()
        if span >= 15:
            b, e, tt = weighted_trend(t[k], r[k], sig[k])
            if np.isfinite(tt) and np.sign(b) == np.sign(sl) and abs(tt) > 2: sup += 1
        else:
            expect = np.sign(sl) * np.sign(np.median(t[k]) - tm)
            lev = np.median(r[k]) / (np.median(sig[k]) / np.sqrt(k.sum()) * 1.25)
            if expect != 0 and lev * expect > 2.5: sup += 1
    return sup


def find_runs(r, series, thr=EP_MIN_OFF, min_len=EP_MIN_RUN):
    """Maximal runs of consecutive (time-ordered) plates with residual beyond thr on the same side.
    Returns list of (start, stop, sign, n_series)."""
    runs = []; n = len(r); i = 0
    while i < n:
        s = np.sign(r[i]) if abs(r[i]) > thr else 0
        if s == 0:
            i += 1; continue
        j = i
        while j + 1 < n and abs(r[j + 1]) > thr and np.sign(r[j + 1]) == s: j += 1
        if j - i + 1 >= min_len:
            runs.append((i, j + 1, int(s), len(set(series[i:j + 1]))))
        i = j + 1
    return runs


def series_sigma_table(stars):
    """Noise floor: robust single-point scatter of the comparison stars, per (series, mag bin)."""
    acc = {}
    for st in stars:
        b = bin_of(st["med0"])
        for s in np.unique(st["series"]):
            acc.setdefault((s, b), []).append(st["r"][st["series"] == s])
    tab = {}
    for k, v in acc.items():
        v = np.concatenate(v)
        if len(v) >= 40: tab[k] = max(mad_sigma(v), 0.03)
    return tab


def bin_of(g):
    return int(np.clip(np.floor((g - BIN_EDGES[0]) / 0.5), 0, len(BIN_EDGES) - 2))


def star_metrics(st, sig_tab, modern=None):
    """Per-star statistics (before calibration against comparators)."""
    t, r, ser = st["t"], st["r"], st["series"]
    out = dict(n_clean=len(t), n_series=len(set(ser)), t_first=t.min(), t_last=t.max(),
               med_mag=st["med0"])
    n_ser = {s: (ser == s).sum() for s in np.unique(ser)}
    out["n_series10"] = sum(v >= MIN_SERIES_PTS for v in n_ser.values())
    out["sigma_rob"] = mad_sigma(r)
    out["amp_p95_p5"] = np.percentile(r, 95) - np.percentile(r, 5)
    sl, se, nb = binned_trend(t, r)
    out.update(slope_per_century=sl * 100, slope_err_per_century=se * 100, n_bins=nb,
               change_span=sl * (t.max() - t.min()) if np.isfinite(sl) else np.nan,
               change_1890_1990=sl * 100)
    b_ = bin_of(st["med0"]); sg = point_sigma(ser, b_, sig_tab)
    wsl, wse, wt = weighted_trend(t, r, sg)
    out.update(wslope_per_century=wsl * 100, wslope_err_per_century=wse * 100, wslope_t=wt)
    out["jk_n"], out["jk_ok"], out["jk_tmin"] = jackknife_series(t, r, ser, sg, wsl)
    out["wsup_trend"] = weighted_series_support(t, r, ser, sg, wsl, np.median(t))
    sel = (t >= 1975) & (t <= 1992)
    out["n_1980s"] = int(sel.sum())
    out["level_1980s"] = float(np.median(st["m_c"][sel])) if sel.sum() >= 8 else np.nan
    if modern is not None:
        out["modern_apass"] = modern.get("apass", np.nan)
        out["modern_gaia_v"] = modern.get("gaia_v", np.nan)
        out["level_minus_apass"] = out["level_1980s"] - modern.get("apass", np.nan)
        out["level_minus_gaiav"] = out["level_1980s"] - modern.get("gaia_v", np.nan)
    # episodes (point-noise-weighted significance of the mean shift of a run)
    b = bin_of(st["med0"]); best = (0.0, 0, 0.0, 0, 0)
    for (i, j, s, ns) in find_runs(r, ser):
        w = np.array([1.0 / sig_tab.get((x, b), 0.15) ** 2 for x in ser[i:j]])
        z = abs(np.sum(w * r[i:j])) / np.sqrt(np.sum(w))
        if ns >= 2 and z > best[0]:
            best = (z, j - i, float(np.median(r[i:j])), ns, float(np.median(t[i:j])))
    out.update(ep_z=best[0], ep_len=best[1], ep_amp=best[2], ep_nseries=best[3], ep_tmid=best[4])
    return out


def series_support(st, sig_tab, out):
    """Number of independent plate series (>=10 pts) supporting each effect.
    scatter: series' own robust scatter > 2x the noise floor of that (series, mag bin).
    trend: series spanning >=15 yr: its own binned Theil-Sen slope has the same sign and |slope| > 2 sigma;
           shorter series: median level offset (> 2.5 sigma) in the direction the global trend predicts for its epoch."""
    t, r, ser = st["t"], st["r"], st["series"]; b = bin_of(st["med0"]); tm = np.median(t)
    sup_scatter = sup_trend = 0
    sl = out.get("slope_per_century", np.nan) / 100.0
    for s in np.unique(ser):
        k = ser == s
        if k.sum() < MIN_SERIES_PTS: continue
        sg = sig_tab.get((s, b))
        if sg is None: continue
        if mad_sigma(r[k]) > 2.0 * sg: sup_scatter += 1
        if not np.isfinite(sl): continue
        span = t[k].max() - t[k].min()
        if span >= 15:
            s_sl, s_se, nbn = binned_trend(t[k], r[k], width=3.0, min_pts=2)
            if np.isfinite(s_sl) and np.sign(s_sl) == np.sign(sl) and abs(s_sl) > 2 * max(s_se, 1e-4): sup_trend += 1
        else:
            expect = np.sign(sl) * np.sign(np.median(t[k]) - tm)
            lev = np.median(r[k]) / (sg / np.sqrt(k.sum()) * 1.25)
            if expect != 0 and lev * expect > 2.5: sup_trend += 1
    return sup_scatter, sup_trend


def fit_color_offset(metrics, deg=2):
    """Robust polynomial of (1980s level - APASS B) against Gaia BP-RP over the field's stars (colour terms of the
    photographic bandpass differ from APASS B). Returns coefficients or None."""
    x = np.array([m.get("bp_rp", np.nan) for m in metrics], float); y = np.array([m.get("level_minus_apass", np.nan) for m in metrics], float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 30: return None
    x, y = x[ok], y[ok]; keep = np.ones(len(x), bool)
    for _ in range(4):
        co = np.polyfit(x[keep], y[keep], deg)
        res = y - np.polyval(co, x); sg = mad_sigma(res)
        keep = np.abs(res) < 3 * max(sg, 0.02)
    return co


def level_resid(m, co):
    if co is None or not np.isfinite(m.get("bp_rp", np.nan)) or not np.isfinite(m.get("level_minus_apass", np.nan)): return np.nan
    return m["level_minus_apass"] - float(np.polyval(co, m["bp_rp"]))


CAL_KEYS = ("sigma_rob", "slope_per_century", "level_resid", "amp_p95_p5", "wslope_per_century", "wslope_t")


def calibrate(metrics, keys=CAL_KEYS):
    """Comparison-star calibration: per metric and magnitude bin, the median and robust sigma over the field's stars
    (bins with <30 stars are merged with neighbours). Returns caltab {(metric, bin): (median, sigma)}, z arrays, rows."""
    g = np.array([m["med_mag"] for m in metrics]); nb = len(BIN_EDGES) - 1
    bins = np.array([bin_of(x) for x in g])
    z = {}; table = []; caltab = {}
    for k in keys:
        v = np.array([m.get(k, np.nan) for m in metrics], float)
        zk = np.full(len(v), np.nan)
        for b in range(nb):
            lo = hi = b
            sel = (bins >= lo) & (bins <= hi) & np.isfinite(v)
            while sel.sum() < 30 and (lo > 0 or hi < nb - 1):
                lo = max(lo - 1, 0); hi = min(hi + 1, nb - 1)
                sel = (bins >= lo) & (bins <= hi) & np.isfinite(v)
            if sel.sum() < 10: continue
            med = np.median(v[sel]); sg = mad_sigma(v[sel])
            if not np.isfinite(sg) or sg <= 0: continue
            mine = (bins == b) & np.isfinite(v)
            zk[mine] = (v[mine] - med) / sg
            table.append((k, b, int(sel.sum()), float(med), float(sg))); caltab[(k, b)] = (float(med), float(sg))
        z[k] = zk
    return z, table, caltab


def apply_z(m, caltab):
    b = bin_of(m["med_mag"])
    def zz(k, v):
        c = caltab.get((k, b))
        return (v - c[0]) / c[1] if c is not None and np.isfinite(v) else np.nan
    m["z_sigma"] = zz("sigma_rob", m["sigma_rob"]); m["z_slope"] = zz("slope_per_century", m["slope_per_century"])
    m["z_level"] = zz("level_resid", m.get("level_resid", np.nan)); m["z_amp"] = zz("amp_p95_p5", m["amp_p95_p5"])
    m["z_wslope"] = zz("wslope_per_century", m.get("wslope_per_century", np.nan)); m["z_wt"] = zz("wslope_t", m.get("wslope_t", np.nan))
    m["classes"] = classify(m)
    return m


# Trend rules compared by inject.py (Dec 2026). "binned" is the v1 rule. The others use the weighted fit:
#   z      which comparator-calibrated z must exceed Z_CAND: "wslope" (slope) or "wt" (slope / its error)
#   floor  "span": |change over the data span| > TREND_MIN_CHANGE;  "rate": |slope| > TREND_MIN_RATE mag per century
#   sup    "old" (v1 per-series binned test, >= 2), "w" (weighted per-series test, >= 2), "jk" (every leave-one-series-out
#          refit keeps the sign with |t| >= JK_T_MIN, at least 2 refits), "none" (diagnostic only, never selectable)
TREND_METHODS = {
    "w_slope_span_old": dict(z="wslope", floor="span", sup="old"),
    "w_t_rate_old": dict(z="wt", floor="rate", sup="old"),
    "w_slope_rate_w": dict(z="wslope", floor="rate", sup="w"),
    "w_t_rate_w": dict(z="wt", floor="rate", sup="w"),
    "w_t_rate_jk": dict(z="wt", floor="rate", sup="jk"),
    "w_t_rate_none": dict(z="wt", floor="rate", sup="none"),
}


def trend_checks(m, method=None):
    """dict of the individual trend conditions (True = passed) for one rule; the trend class needs all of them."""
    method = method or TREND_METHOD
    f = lambda k: m.get(k, np.nan) if np.isfinite(m.get(k, np.nan)) else 0.0
    if method == "binned":
        return dict(z=abs(f("z_slope")) > Z_CAND, floor=abs(f("change_span")) > TREND_MIN_CHANGE,
                    signif=abs(f("slope_per_century")) > 3 * f("slope_err_per_century"), support=m["sup_trend"] >= MIN_SERIES_SUPPORT)
    p = TREND_METHODS[method]
    span = m["t_last"] - m["t_first"]
    floor = (abs(f("wslope_per_century")) * span / 100 > TREND_MIN_CHANGE) if p["floor"] == "span" else (abs(f("wslope_per_century")) > TREND_MIN_RATE)
    sup = {"old": m["sup_trend"] >= MIN_SERIES_SUPPORT, "w": m.get("wsup_trend", 0) >= MIN_SERIES_SUPPORT,
           "jk": m.get("jk_n", 0) >= 2 and m.get("jk_ok", 0) == m.get("jk_n", 0), "none": True}[p["sup"]]
    return dict(z=abs(f("z_" + p["z"])) > Z_CAND, floor=floor, signif=abs(f("wslope_t")) > TREND_T_MIN, support=sup)


def classify(m, method=None):
    """Frozen candidate rule. m: metrics dict incl. z_* and support counts. Returns list of classes."""
    cls = []
    f = lambda k: m.get(k, np.nan) if np.isfinite(m.get(k, np.nan)) else 0.0
    if m["n_clean"] < MIN_CLEAN or m["n_series10"] < 2: return cls
    method = method or TREND_METHOD
    if all(trend_checks(m, method).values()):
        sl = m["slope_per_century"] if method == "binned" else m["wslope_per_century"]
        cls.append("TREND_FADE" if sl > 0 else "TREND_BRIGHTEN")
    if abs(f("z_level")) > Z_CAND and abs(f("level_resid")) > LEVEL_MIN_DIFF and m["n_1980s"] >= 8:
        cls.append("LEVEL_VS_MODERN")
    if m["ep_z"] > Z_CAND and m["ep_len"] >= EP_MIN_RUN and abs(m["ep_amp"]) > EP_MIN_OFF and m["ep_nseries"] >= 2:
        cls.append("EPISODE_DIM" if m["ep_amp"] > 0 else "EPISODE_BRIGHT")
    if f("z_sigma") > Z_CAND and f("amp_p95_p5") > AMP_MIN and m["sup_scatter"] >= MIN_SERIES_SUPPORT:
        cls.append("AMPLITUDE")
    return cls


def analyse_field(stars):
    """stars: list of cleaned dicts (g, t, m, series, plate, modern, source_id). Returns (stars, metrics, caltable_rows, ctx)."""
    stars = [s for s in stars if len(s["t"]) >= MIN_CLEAN]
    if len(stars) < 30: return stars, [], [], None
    offsets = plate_offsets(stars)
    sig_tab = series_sigma_table(stars)
    metrics = []
    for st in stars:
        m = star_metrics(st, sig_tab, st.get("modern"))
        m["g"] = st["g"]; m["source_id"] = st.get("source_id"); m["bp_rp"] = st.get("bp_rp", np.nan)
        m["sup_scatter"], m["sup_trend"] = series_support(st, sig_tab, m)
        metrics.append(m)
    co = fit_color_offset(metrics)
    for m in metrics: m["level_resid"] = level_resid(m, co)
    z, table, caltab = calibrate(metrics)
    for m in metrics: apply_z(m, caltab)
    return stars, metrics, table, dict(offsets=offsets, sig_tab=sig_tab, caltab=caltab, color_coef=co)


def score_star(st, ctx):
    """Score one (possibly modified/injected) star against a field's frozen comparison calibration."""
    st = dict(st)
    st["med0"] = float(np.median(st["m"])); st["grp"] = mag_group(st["med0"])
    adj = np.array([ctx["offsets"].get((p, st["grp"]), 0.0) for p in st["plate"]])
    st["m_c"] = st["m"] - adj
    st["r"] = st["m_c"] - np.median(st["m_c"])
    m = star_metrics(st, ctx["sig_tab"], st.get("modern"))
    m["g"] = st["g"]; m["source_id"] = st.get("source_id"); m["bp_rp"] = st.get("bp_rp", np.nan)
    m["sup_scatter"], m["sup_trend"] = series_support(st, ctx["sig_tab"], m)
    m["level_resid"] = level_resid(m, ctx.get("color_coef"))
    return apply_z(m, ctx["caltab"])
