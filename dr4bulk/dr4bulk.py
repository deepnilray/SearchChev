"""SearchChev DR4 bulk search: periodic variables in Gaia DR4 epoch photometry at dec < -30.
One work unit = one EpochPhotometry bulk file.  See README.md.
  python dr4bulk.py FILE.parquet-relative-path OUTDIR [--phase validation|search]"""
import os, sys, time, json, argparse, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/"
FMIN, FMAX, OVERSAMPLE = 0.05, 50.0, 5
MIN_EPOCHS, FAP_MAX, AMP_MIN = 40, 1e-10, 0.05
GMIN, GMAX, RUWE_MAX = 12.0, 19.0, 1.4
PREF_CHI2, ERR_FLOOR, PREF_TOP = 2.5, 0.003, 0.05     # prefilter; LS runs on at most the top PREF_TOP fraction (by chi2) of the stars with >= 40 epochs
PREF_TOP_ = PREF_TOP          # prefilter: reduced chi2 about the median, error floor added in quadrature
PERIOD_TABLES = ["VariEclipsingBinary", "VariRotationModulation", "VariShortTimescale", "VariLongPeriodVariable",
                 "VariRrlyrae", "VariCepheid", "VariCompactCompanion", "VariPlanetaryTransit", "VariPmsOscillator", "VariYso"]

# ---------------------------------------------------------------- bulk-file access
def _open(path):
    import fsspec
    return fsspec.filesystem("https").open(BASE + path, block_size=4 * 2 ** 20)

def retry(fn, tries=6, what=""):
    for k in range(tries):
        try: return fn()
        except Exception as e:
            print("retry", what, repr(e)[:150], flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError("failed: " + what)

def read_rowgroups(path, columns, rg=None, filt=None):
    import pyarrow.parquet as pq
    def go():
        with _open(path) as f:
            pf = pq.ParquetFile(f)
            idx = range(pf.num_row_groups) if rg is None else rg
            return [pf.read_row_group(r, columns=columns).to_pandas() for r in idx]
    parts = retry(go, what=path)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=columns)

_foot = {}
def footer(path):
    if path not in _foot:
        import pyarrow.parquet as pq
        def go():
            with _open(path) as f:
                m = pq.ParquetFile(f).metadata
            j = m.schema.names.index("source_id")
            return [(m.row_group(r).column(j).statistics.min, m.row_group(r).column(j).statistics.max) for r in range(m.num_row_groups)]
        _foot[path] = retry(go, what="footer " + path)
    return _foot[path]

def region_range(fn):
    """source_id interval covered by the region cell named in a bulk file path."""
    reg = fn.split("region=")[1].split("/")[0]
    L = len(reg) - 1
    p = int(reg[0], 12) * 4 ** L + (int(reg[1:], 4) if L else 0)
    w = 4 ** (12 - L) << 35
    return p * w, (p + 1) * w

_lists = {}
def table_files(table):
    if table not in _lists:
        _lists[table] = [l.split("\t")[0].lstrip("./") for l in open(os.path.join(HERE, "lists", table + ".txt")) if l.strip()]
    return _lists[table]

def table_rows(table, lo, hi, columns, folder):
    """rows with lo <= source_id <= hi from a bulk table (GaiaSource or a Variability table)."""
    out = []
    for fn in table_files(table):
        a, b = region_range(fn)
        if b <= lo or a > hi: continue
        path = (folder + "/" if folder else "") + table + "/" + fn
        rgs = [r for r, (x, y) in enumerate(footer(path)) if y >= lo and x <= hi]
        if not rgs: continue
        d = read_rowgroups(path, columns, rgs)
        out.append(d[(d.source_id >= lo) & (d.source_id <= hi)])
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=columns)

# ---------------------------------------------------------------- stars that straddle two epoch files
EP_COLS = ["source_id", "g_obs_time", "g_mag", "g_flux_over_error"]
_ep = {}
def epoch_files():
    """all EpochPhotometry bulk files in source_id order (epoch_files.txt) and the set of files this survey processes."""
    if not _ep:
        _ep["all"] = [l.split("\t")[0].strip().lstrip("./") for l in open(os.path.join(HERE, "epoch_files.txt")) if l.strip()]
        _ep["idx"] = {f: i for i, f in enumerate(_ep["all"])}
        _ep["south"] = {l.split("\t")[1].strip() for l in open(os.path.join(HERE, "south_files.txt")) if l.strip()}
    return _ep

def rows_of(fn, sid):
    """rows of source sid in bulk file fn: every row group whose [min, max] holds sid (as locate in p2_github.py)."""
    path = "Photometry/EpochPhotometry/" + fn
    rgs = [r for r, (a, b) in enumerate(footer(path)) if a <= sid <= b]
    if not rgs: return pd.DataFrame(columns=EP_COLS)
    d = read_rowgroups(path, EP_COLS, rgs)
    return d[d.source_id == sid]

PROCESSED = None   # names of the files the current phase processes (runner.py sets it); None = every south file

def complete_boundaries(fn, ep, st):
    """A star's transits can continue in the neighbouring bulk file. Each star is analysed once, by the processed file
    holding its first rows: the first star of this file is dropped when a processed earlier file also holds it (that file
    completes it), otherwise its earlier rows are added; the last star gets its rows from the following file(s)."""
    E = epoch_files(); i = E["idx"].get(fn)
    st["boundary_first"] = st["boundary_last"] = "none"; st["boundary_rows_added"] = 0
    if i is None or not len(ep): return ep
    s0, s1 = int(ep.source_id.min()), int(ep.source_id.max())
    parts = [ep]
    # --- first star: walk back while earlier files hold it
    prev, j, owned_earlier = [], i - 1, False
    while j >= 0:
        d = rows_of(E["all"][j], s0)
        if not len(d): break
        if E["all"][j] in (E["south"] if PROCESSED is None else PROCESSED): owned_earlier = True; break
        prev.append(d); j -= 1
    if owned_earlier:
        parts = [ep[ep.source_id != s0]]; st["boundary_first"] = "dropped (completed by an earlier file)"
    elif prev:
        parts = prev[::-1] + parts; st["boundary_first"] = "extended"; st["boundary_rows_added"] += sum(len(x) for x in prev)
    # --- last star: walk forward while later files hold it (unless it was just dropped as the first star)
    if not (owned_earlier and s1 == s0):
        j = i + 1
        while j < len(E["all"]):
            d = rows_of(E["all"][j], s1)
            if not len(d): break
            parts.append(d); st["boundary_last"] = "extended"; st["boundary_rows_added"] += len(d); j += 1
    out = pd.concat(parts, ignore_index=True) if len(parts) > 1 else parts[0]
    return out.sort_values("source_id", kind="mergesort").reset_index(drop=True)

# ---------------------------------------------------------------- alias handling
# Deviations 1-2 (FROZEN.md): copy of ../lunar_alias.py, kept identical by exhaustive/tests
# >>> LUNAR COPY BEGIN
import math as _math
import numpy as _np

LUNAR = 29.530589
NEW_MOON_MJD = 51550.2597
GAIA_MJD_OFFSET = 55197.0
TOL = 0.005
LUNAR_R_MIN = 0.3
LUNAR_P_MAX = 0.01
LUNAR_N_MIN = 30
LUNAR_HARD = (1.0 / (1.0 - 1.0 / LUNAR), 1.0 / (1.0 + 1.0 / LUNAR), LUNAR)
LUNAR_HARMONIC = tuple(sorted({b * k for b in LUNAR_HARD for k in (2, 3)} | {b / k for b in LUNAR_HARD for k in (2, 3)}))


def _near(p, windows):
    return any(abs(p - w) / w < TOL for w in windows)


def lunar_class(period):
    """'HARD', 'HARMONIC' or '' for a period in days (non-finite or <= 0 gives '')."""
    try:
        p = float(period)
    except (TypeError, ValueError):
        return ""
    if not _math.isfinite(p) or p <= 0:
        return ""
    if _near(p, LUNAR_HARD):
        return "HARD"
    return "HARMONIC" if _near(p, LUNAR_HARMONIC) else ""


def lunar_illumination(t_mjd):
    """Illuminated fraction of the Moon (mean synodic phase) at MJD t."""
    t = _np.asarray(t_mjd, float)
    if t.size and _np.nanmedian(t) > 2.0e6:     # JD given: convert to MJD
        t = t - 2400000.5
    ph = ((t - NEW_MOON_MJD) / LUNAR) % 1.0
    return 0.5 * (1.0 - _np.cos(2.0 * _np.pi * ph))


def _ranks(x):
    o = _np.argsort(x, kind="mergesort"); r = _np.empty(len(x), float); r[o] = _np.arange(len(x))
    xs = x[o]; i = 0
    while i < len(xs):                      # average ranks over ties
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = 0.5 * (i + j)
        i = j + 1
    return r


def lunar_phase_test(t_mjd, m, period, e=None):
    """Spearman rho and two-sided p (t approximation, normal tail) between squared phase-folded residuals (divided by
    the errors e when given) and lunar illumination.  reject = rho >= LUNAR_R_MIN and p < LUNAR_P_MAX and n >= LUNAR_N_MIN."""
    t = _np.asarray(t_mjd, float); y = _np.asarray(m, float)
    w = _np.ones_like(y) if e is None else _np.asarray(e, float)
    ok = _np.isfinite(t) & _np.isfinite(y) & _np.isfinite(w) & (w > 0); t, y, w = t[ok], y[ok], w[ok]
    n = len(t)
    if n < LUNAR_N_MIN or not (period > 0):
        return dict(lunar_rho=_np.nan, lunar_p=_np.nan, lunar_n=n, lunar_reject=False)
    nb = int(min(50, max(8, n // 10)))
    b = _np.minimum((((t / period) % 1.0) * nb).astype(int), nb - 1)
    med = _np.full(nb, _np.nan)
    for k in range(nb):
        s = y[b == k]
        if len(s):
            med[k] = _np.median(s)
    res2 = ((y - med[b]) / w) ** 2
    x, z = _ranks(res2), _ranks(lunar_illumination(t))
    if _np.std(x) == 0 or _np.std(z) == 0:
        return dict(lunar_rho=_np.nan, lunar_p=_np.nan, lunar_n=n, lunar_reject=False)
    rho = float(_np.corrcoef(x, z)[0, 1])
    tt = rho * _math.sqrt((n - 2) / max(1e-12, 1.0 - rho * rho))
    p = float(_math.erfc(abs(tt) / _math.sqrt(2.0)))
    return dict(lunar_rho=rho, lunar_p=p, lunar_n=n, lunar_reject=bool(rho >= LUNAR_R_MIN and p < LUNAR_P_MAX))


def lunar_verdict(period, t_mjd=None, m=None, e=None):
    """('' | 'LUNAR_HARD' | 'LUNAR_HARMONIC' | 'LUNAR_HARMONIC_REJECTED', test dict).  A harmonic with no light curve
    given stays LUNAR_HARMONIC (kept)."""
    c = lunar_class(period)
    if c == "HARD":
        return "LUNAR_HARD", {}
    if c == "HARMONIC":
        if t_mjd is None or m is None:
            return "LUNAR_HARMONIC", {}
        r = lunar_phase_test(t_mjd, m, float(period), e)
        return ("LUNAR_HARMONIC_REJECTED" if r["lunar_reject"] else "LUNAR_HARMONIC"), r
    return "", {}


def lunar_reject(period, t_mjd=None, m=None, e=None):
    """True if the period is in a hard window, or a harmonic that fails the lunar-phase test."""
    return lunar_verdict(period, t_mjd, m, e)[0] in ("LUNAR_HARD", "LUNAR_HARMONIC_REJECTED")
# <<< LUNAR COPY END

ALIAS_BASE = {"1d": 1.0, "6h": 4.0, "1yr": 1 / 365.25, "63d": 1 / 63.0}
def alias_flag(f):
    """name of the sampling frequency f is within 2% of (or a low harmonic / sub-harmonic of), else ''.
    'lunar' (hard lunar windows, deviations 1-2) is checked first."""
    if f > 0 and lunar_class(1 / f) == "HARD": return "lunar"
    for name, f0 in ALIAS_BASE.items():
        if abs(f / f0 - 1) < 0.02: return name
        for k in (2, 3, 4):
            if abs(f / (k * f0) - 1) < 0.005 or abs(f / (f0 / k) - 1) < 0.005: return f"{name}x{k}"
    return ""

# ---------------------------------------------------------------- per-source analysis
def prefilter_stats(t, m, e):
    """median mag, reduced chi2 about the median, and amplitude = noise-subtracted 2-98 percentile range (a 5-95 range
    misses narrow eclipses, which occupy < 5 per cent of the orbit)."""
    med = np.median(m)
    chi2 = np.sum(((m - med) / e) ** 2) / (len(m) - 1)
    p2, p98 = np.percentile(m, [2, 98])
    amp = float(np.sqrt(max((p98 - p2) ** 2 - (4.11 * np.median(e)) ** 2, 0.0)))
    return med, chi2, amp

def periodogram(t, m, e):
    from nifty_ls import lombscargle
    from astropy.timeseries import LombScargle
    T = t.max() - t.min()
    Nf = int(np.ceil((FMAX - FMIN) * T * OVERSAMPLE))
    r = lombscargle(t, m, e, fmin=FMIN, fmax=FMAX, Nf=Nf, backend="finufft")
    f = r.freq(); p = np.asarray(r.power)
    j = int(np.argmax(p)); pw = float(p[j])
    fap = float(LombScargle(t, m, e).false_alarm_probability(pw, method="baluev", minimum_frequency=FMIN, maximum_frequency=FMAX))
    return float(f[j]), pw, fap

def analyse_source(t, m, e, do_events=True, run_ls=None):
    """All per-star computation on one light curve (time-sorted): rare-event features and, when the star passes the
    variability prefilter, the Lomb-Scargle period.  Used by the survey and by the injection tests (same code)."""
    import events
    out = {}
    try: out["feat"] = events.features({"G": (t, m, e)}) if do_events else None
    except Exception: out["feat"] = None
    if run_ls is None:          # standalone use (tests, injection): apply the prefilter here
        run_ls = prefilter_ok(t, m, e)
    if run_ls:
        med, chi2, amp = prefilter_stats(t, m, e)
        out["ls"] = periodogram(t, m, e) + (med, chi2, amp)
    return out

def prefilter_ok(t, m, e):
    if len(t) >= MIN_EPOCHS and GMIN <= np.median(m) <= GMAX:
        _, chi2, amp = prefilter_stats(t, m, e)
        return bool(chi2 >= PREF_CHI2 and amp >= AMP_MIN)
    return False

_G = {}
def work(i):
    sid, t, m, e = _G["srcs"][i]
    out = analyse_source(t, m, e, _G["do_events"], run_ls=(sid in _G["ls_set"])); out["source_id"] = sid
    return out

def lc_cuts(A):
    """Cuts that use only the light curve: FAP, amplitude, magnitude range, alias rejection.  A needs columns
    passed, fap, amp, gmed, period.  Returns the boolean mask and the alias label."""
    alias = np.array([alias_flag(1 / p) if np.isfinite(p) else "" for p in A.period])
    if "lunar" in A:   # deviation 2: a lunar harmonic is kept unless it failed the lunar-phase test
        alias = np.where((alias == "") & (A["lunar"].fillna("").values == "LUNAR_HARMONIC_REJECTED"), "lunar_harmonic", alias)
    ok = (A.passed.values & (A.fap.values < FAP_MAX) & (A.amp.values > AMP_MIN) & (A.gmed.values >= GMIN) & (A.gmed.values <= GMAX))
    return ok & (alias == ""), alias

GS_COLS = ["source_id", "ra", "dec", "ruwe", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "pmra", "pmdec",
           "phot_variable_flag", "phot_variable_best_class", "classprob_dsc_combmod_quasar", "classprob_dsc_combmod_galaxy",
           "classprob_dsc_combmod_star"]

def close_neighbours(gs, radius_arcsec):
    """for every source: G of the brightest other source within radius (nan if none)."""
    from scipy.spatial import cKDTree
    ra, de = np.radians(gs.ra.values), np.radians(gs.dec.values)
    xyz = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
    tr = cKDTree(xyz); pairs = tr.query_pairs(2 * np.sin(np.radians(radius_arcsec / 3600) / 2), output_type="ndarray")
    g = gs.phot_g_mean_mag.values; best = np.full(len(gs), np.nan)
    for a, b in ((pairs[:, 0], pairs[:, 1]), (pairs[:, 1], pairs[:, 0])):
        np.fmin.at(best, a, g[b])
    return best

def process(fn, outdir, phase, do_events=True):
    t0 = time.time()
    os.makedirs(outdir, exist_ok=True)
    import hashlib
    st = {"file": fn, "phase": phase, "events": do_events, "ncpu": os.cpu_count(),
          "code_sha": hashlib.sha256(b"".join(open(os.path.join(HERE, x), "rb").read() for x in ("dr4bulk.py", "events.py"))).hexdigest()[:16]}
    ep = read_rowgroups("Photometry/EpochPhotometry/" + fn, EP_COLS)
    st["epoch_rows"] = len(ep)
    ep = complete_boundaries(fn, ep, st)
    st["t_read_s"] = round(time.time() - t0)
    ep = ep[np.isfinite(ep.g_mag) & np.isfinite(ep.g_flux_over_error) & (ep.g_flux_over_error > 0) & np.isfinite(ep.g_obs_time)]
    if not len(ep):   # e.g. a file holding only one star that an earlier file completes
        st["n_candidates"] = 0; st["empty_after_boundaries"] = True; st["seconds"] = round(time.time() - t0)
        json.dump(st, open(os.path.join(outdir, "done.json"), "w"), indent=1); return st
    sidv = ep.source_id.values
    gs = table_rows("GaiaSource", int(sidv.min()), int(sidv.max()), GS_COLS, "").drop_duplicates("source_id")
    gs["nb_g_5as"] = close_neighbours(gs, 5.0); gs["nb_g_3as"] = close_neighbours(gs, 3.0)
    gs = gs.set_index("source_id")
    st["t_gaiasource_s"] = round(time.time() - t0)
    cuts = np.flatnonzero(np.diff(sidv)) + 1
    starts = np.r_[0, cuts]; ends = np.r_[cuts, len(sidv)]
    tt = ep.g_obs_time.values.astype(float); mm = ep.g_mag.values.astype(float)
    ee = np.hypot(1.0857 / ep.g_flux_over_error.values.astype(float), ERR_FLOOR)
    st["n_sources_epochs"] = len(starts)
    srcs = []
    south = gs.dec.reindex(sidv[starts]).values < -30
    for k, (s, en) in enumerate(zip(starts, ends)):
        if not south[k] or en - s < (15 if do_events else MIN_EPOCHS): continue
        t = tt[s:en]; m = mm[s:en]; e = ee[s:en]
        o = np.argsort(t); srcs.append((int(sidv[s]), t[o], m[o], e[o]))
    st["n_south_sources"] = len(srcs)
    st["t_prefilter_s"] = round(time.time() - t0)
    pre = np.array([(prefilter_stats(t, m, e)[1] if prefilter_ok(t, m, e) else -1.0) for _, t, m, e in srcs]) if srcs else np.array([])
    n40 = sum(1 for x in srcs if len(x[1]) >= MIN_EPOCHS)
    ncap = int(PREF_TOP * n40); order = np.argsort(-pre)
    sel = [i for i in order[:ncap] if pre[i] > 0]
    st["n_prefilter_raw"] = int((pre > 0).sum()); st["n_ls_run"] = len(sel)
    _G["ls_set"] = {srcs[i][0] for i in sel}
    _G["srcs"] = srcs; _G["do_events"] = do_events
    nw = int(os.environ.get("NWORKERS", os.cpu_count() or 1))
    import multiprocessing as mp
    if nw > 1:
        with mp.get_context("fork").Pool(nw) as pool: res = pool.map(work, range(len(srcs)), chunksize=64)
    else: res = [work(i) for i in range(len(srcs))]
    lcmap = {r[0]: r for r in srcs}
    rows, frows = [], []
    for r in res:
        sid = r["source_id"]
        if r.get("feat") is not None:
            f = dict(r["feat"]); f["source_id"] = sid
            if "ls" in r: f["period"] = 1 / r["ls"][0]; f["ls_power"] = r["ls"][1]; f["log_fap"] = float(np.log10(max(r["ls"][2], 1e-300)))
            frows.append(f)
        t_ = lcmap[sid][1]
        if len(t_) >= MIN_EPOCHS:
            med = float(np.median(lcmap[sid][2])); _, chi2, amp = prefilter_stats(t_, lcmap[sid][2], lcmap[sid][3])
            row = dict(source_id=sid, n=len(t_), gmed=med, chi2=chi2, amp=amp, passed="ls" in r, period=np.nan, power=np.nan, fap=np.nan, lunar="")
            if "ls" in r:
                row.update(period=1 / r["ls"][0], power=r["ls"][1], fap=r["ls"][2])
                row["lunar"] = lunar_verdict(row["period"], t_ + GAIA_MJD_OFFSET, lcmap[sid][2], lcmap[sid][3])[0]   # deviation 2
            rows.append(row)
    A = pd.DataFrame(rows, columns=["source_id", "n", "gmed", "chi2", "amp", "passed", "period", "power", "fap", "lunar"])
    st["n_south_ge40"] = len(A); st["n_prefilter_pass"] = int(A.passed.sum())
    st["prefilter_fraction"] = round(st["n_prefilter_pass"] / max(len(A), 1), 4)
    st["t_ls_s"] = round(time.time() - t0)
    A = A.join(gs[["ra", "dec", "ruwe", "phot_g_mean_mag", "phot_variable_flag", "phot_variable_best_class", "nb_g_5as"]], on="source_id")
    _, A["alias"] = lc_cuts(A)
    # --- candidate cuts
    c = A[A.passed & (A.fap < FAP_MAX) & (A.amp > AMP_MIN) & (A.gmed >= GMIN) & (A.gmed <= GMAX)].copy()
    st["n_fap_amp"] = len(c)
    c = c[c.alias == ""]; st["n_not_alias"] = len(c)
    c = c[c.ruwe < RUWE_MAX]; st["n_ruwe"] = len(c)
    # no Gaia neighbour within 5" brighter than (candidate G + 1)
    c = c[~(c.nb_g_5as < c.phot_g_mean_mag + 1)]
    st["n_no_neighbour"] = len(c)
    # --- prior art inside DR4: any period-publishing Variability table
    if len(c):
        lo2, hi2 = int(c.source_id.min()), int(c.source_id.max())
        hit = {}
        for tb in PERIOD_TABLES:
            d = table_rows(tb, lo2, hi2, ["source_id"], "Variability")
            for s_ in d.source_id: hit.setdefault(int(s_), []).append(tb)
        cr = table_rows("VariClassifierResult", lo2, hi2, ["source_id", "classifier_best_class_name", "classifier_best_class_prob"], "Variability")
        cr = cr.drop_duplicates("source_id").set_index("source_id")
        c["dr4_period_tables"] = [";".join(hit.get(int(s_), [])) for s_ in c.source_id]
        c["dr4_vari_class"] = [cr.classifier_best_class_name.get(int(s_), "") for s_ in c.source_id]
        c["dr4_vari_class_prob"] = [cr.classifier_best_class_prob.get(int(s_), np.nan) for s_ in c.source_id]
        st["n_dr4_period_published"] = int((c.dr4_period_tables != "").sum())
        c = c[c.dr4_period_tables == ""]
    st["n_candidates"] = len(c)
    c.to_csv(os.path.join(outdir, "candidates_raw.csv"), index=False)
    for r in c.itertuples():
        _, t, m, e = lcmap[r.source_id]
        np.savez_compressed(os.path.join(outdir, f"lc_{r.source_id}.npz"), t=t, mag=m, err=e, period=r.period)
    # --- rare events on all southern stars
    if do_events and frows:
        import events as ev
        F = pd.DataFrame(frows).join(gs[["ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "pmra", "pmdec",
                                         "phot_variable_flag", "phot_variable_best_class", "ruwe", "nb_g_3as",
                                         "classprob_dsc_combmod_quasar", "classprob_dsc_combmod_galaxy", "classprob_dsc_combmod_star"]], on="source_id")
        cls = F[["classprob_dsc_combmod_quasar", "classprob_dsc_combmod_galaxy", "classprob_dsc_combmod_star"]].fillna(0).values
        F["gaia_class"] = np.array(["QSO", "GALAXY", "STAR"])[cls.argmax(1)]
        F["flagged_variable"] = F.phot_variable_flag.astype(str).str.upper().str.contains("VARIABLE") & ~F.phot_variable_flag.astype(str).str.upper().str.contains("NOT")
        F["possible_variable"] = False
        clean = F[F.nb_g_3as.isna()]
        parts, keep = [], {}
        for name, fnc, top in (("dips", ev.search_dips, 50), ("impact", ev.search_impact, 50), ("step", ev.search_step, 50), ("anomaly", ev.search_anomaly, 5)):
            try: r = fnc(clean).head(top).copy()
            except Exception as ex: print("event search failed", name, ex); continue
            r.insert(0, "kind", name); parts.append(r)
            for s_ in r.source_id: keep[int(s_)] = 1
        E = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
        E.round(5).to_csv(os.path.join(outdir, "events_raw.csv"), index=False)
        np.savez_compressed(os.path.join(outdir, "events_lc.npz"),
                            **{str(s_): np.vstack(lcmap[s_][1:]) for s_ in keep if s_ in lcmap})
        st["n_events"] = {k: int((E.kind == k).sum()) for k in ("dips", "impact", "step", "anomaly")} if len(E) else {}
    if phase == "validation":   # compact table of every south source (used to score recovery of known VSX variables)
        A.round({"ra": 5, "dec": 5, "gmed": 3, "chi2": 2, "amp": 3, "period": 6, "power": 4}).to_csv(os.path.join(outdir, "allstats.csv.gz"), index=False)
    st["seconds"] = round(time.time() - t0)
    json.dump(st, open(os.path.join(outdir, "done.json"), "w"), indent=1)
    print(json.dumps(st), flush=True)
    return st

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("file"); ap.add_argument("out"); ap.add_argument("--phase", default="search")
    ap.add_argument("--no-events", action="store_true")
    a = ap.parse_args(); process(a.file, a.out, a.phase, not a.no_events)
