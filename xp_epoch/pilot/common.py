"""Shared helpers for the xp-epoch pilot: bulk-file access, ESA TAP, SIMBAD TAP, and the spectral statistics.
The statistics live here so unit tests, the pilot and the full search use the same code."""
import time, io, csv
import numpy as np, pandas as pd

HOST = "https://gaia-dr4.eu-1.cdn77-storage.com/"
PROD = "Gaia/gdr4/Golden_sample/XpEpochSpectrumGoldenSample/"
TAP = "https://gea.esac.esa.int/tap-server/tap"
SIMBADS = ["https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]
_S = None
def session():
    global _S
    if _S is None:
        import requests
        _S = requests.Session(); _S.headers["User-Agent"] = "searchchev-xp-epoch"
    return _S
COLS = ["source_id", "transit_id", "bp_gate", "rp_gate", "bp_ac_window_centre", "rp_ac_window_centre", "window_class",
        "bp_obs_time", "bp_pseudo_wavelength", "bp_flux", "bp_flux_error", "bp_masked_samples",
        "rp_pseudo_wavelength", "rp_flux", "rp_flux_error", "rp_masked_samples"]
NS = 60            # samples per band
WIN = 3            # sliding window width (samples) for local statistics


def retry(fn, tries=5, what=""):
    for k in range(tries):
        try:
            return fn()
        except Exception as e:
            print("retry", what, repr(e)[:200], flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError("failed: " + what)


def tap(q, maxwait=1800, tries=3):
    """ESA Gaia TAP async query -> DataFrame (raises on failure)."""
    S = session()
    def go():
        r = S.post(TAP + "/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN"},
                   timeout=120, allow_redirects=False)
        loc = r.headers.get("Location")
        if not loc: raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
        t0, ph = time.time(), ""
        while time.time() - t0 < maxwait:
            ph = S.get(loc + "/phase", timeout=60).text.strip()
            if ph in ("COMPLETED", "ERROR", "ABORTED"): break
            time.sleep(4)
        if ph != "COMPLETED": raise RuntimeError(f"phase {ph}: " + S.get(loc + "/error", timeout=60).text[:300])
        return pd.read_csv(io.StringIO(S.get(loc + "/results/result", timeout=600).text))
    return retry(go, tries, "tap " + q[:80])


def simbad(q):
    S = session(); last = None
    for url in SIMBADS:
        try:
            r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "MAXREC": "200000"}, timeout=600)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                print("SIMBAD via", url, flush=True)
                return pd.read_csv(io.StringIO(r.text))
            last = f"{url}: HTTP {r.status_code} {r.text[:200]}"
        except Exception as e:
            last = f"{url}: {e!r}"
    raise RuntimeError("SIMBAD failed: " + str(last))


def file_list():
    t = session().get(HOST + PROD + "_data_file_sizes.txt", timeout=120).text
    return [l.split()[0].lstrip("./") for l in t.splitlines() if l.strip() and l.split()[-1].isdigit()]


def region_range(fn):
    """source_id interval covered by the region cell named in a bulk file path (same scheme as dr4bulk.region_range)."""
    reg = fn.split("region=")[1].split("/")[0]
    L = len(reg) - 1
    p = int(reg[0], 12) * 4 ** L + (int(reg[1:], 4) if L else 0)
    w = 4 ** (12 - L) << 35
    return p * w, (p + 1) * w


def _fs():
    import fsspec, aiohttp
    return fsspec.filesystem("https", client_kwargs={"timeout": aiohttp.ClientTimeout(total=3600)})


def footer(fn, fs=None):
    """[(rg, min_sid, max_sid, nrows)] for one bulk file."""
    import pyarrow.parquet as pq
    fs = fs or _fs()
    def go():
        with fs.open(HOST + PROD + fn, block_size=2 ** 20) as f:
            m = pq.ParquetFile(f).metadata
        j = m.schema.names.index("source_id")
        return [(r, m.row_group(r).column(j).statistics.min, m.row_group(r).column(j).statistics.max, m.row_group(r).num_rows)
                for r in range(m.num_row_groups)]
    return retry(go, 4, "footer " + fn)


def read_rg(fn, rg, columns=COLS, fs=None):
    import pyarrow.parquet as pq
    fs = fs or _fs()
    def go():
        with fs.open(HOST + PROD + fn, block_size=8 * 2 ** 20) as f:
            return pq.ParquetFile(f).read_row_group(rg, columns=columns).to_pandas()
    return retry(go, 4, f"rg {fn}:{rg}")


# ------------------------------------------------------------------ per-source arrays and statistics
def mask_of(ms, n=NS):
    """bp/rp_masked_samples -> boolean array, True = masked. Accepts a list of sample indices or a 0/1 array of length n."""
    m = np.zeros(n, bool)
    if ms is None: return m
    a = np.asarray(ms)
    if a.size == 0: return m
    if a.size == n:                     # per-sample flag array (an index list of every sample means the same thing)
        return a != 0 if not np.array_equal(np.sort(a), np.arange(n)) else np.ones(n, bool)
    a = a[(a >= 0) & (a < n)].astype(int)
    m[a] = True
    return m


def _regrid(u, f, e, m, ref):
    """move one transit's band onto the source's reference pseudo-wavelength grid (linear in flux and error,
    a target sample is masked if either neighbouring source sample is masked or it lies outside the transit's grid)."""
    if np.allclose(u, ref, atol=0.02): return f, e, m
    o = np.argsort(u); u, f, e, m = u[o], f[o], e[o], m[o]
    f2 = np.interp(ref, u, f); e2 = np.interp(ref, u, e)
    j = np.clip(np.searchsorted(u, ref), 1, len(u) - 1)
    m2 = m[j] | m[j - 1] | (ref < u[0] - 1e-6) | (ref > u[-1] + 1e-6)
    return f2, e2, m2


def source_arrays(d):
    """rows of one source -> t (T,), F (T,120), E (T,120), M (T,120) with BP samples 0..59, RP 60..119, all transits
    on one pseudo-wavelength grid per band (the median grid of the source's transits).
    Transits lacking either band, or with a non-60 array, are dropped."""
    rows = []
    for r in d.itertuples(index=False):
        arrs = (r.bp_pseudo_wavelength, r.bp_flux, r.bp_flux_error, r.rp_pseudo_wavelength, r.rp_flux, r.rp_flux_error)
        if any(a is None or len(a) != NS for a in arrs): continue
        rows.append(r)
    if not rows: return None
    refb = np.median(np.array([r.bp_pseudo_wavelength for r in rows], float), axis=0)
    refr = np.median(np.array([r.rp_pseudo_wavelength for r in rows], float), axis=0)
    t, F, E, M, C = [], [], [], [], []
    for r in rows:
        mb, mr = mask_of(r.bp_masked_samples), mask_of(r.rp_masked_samples)
        fb, eb, mb = _regrid(np.asarray(r.bp_pseudo_wavelength, float), np.asarray(r.bp_flux, float), np.asarray(r.bp_flux_error, float), mb, refb)
        fr, er, mr = _regrid(np.asarray(r.rp_pseudo_wavelength, float), np.asarray(r.rp_flux, float), np.asarray(r.rp_flux_error, float), mr, refr)
        f = np.concatenate([fb, fr]); e = np.concatenate([eb, er]); m = np.concatenate([mb, mr])
        m |= ~np.isfinite(f) | ~np.isfinite(e) | (e <= 0)
        t.append(r.bp_obs_time); F.append(f); E.append(e); M.append(m)
        C.append(covariates(r))
    return np.array(t, float), np.array(F), np.array(E), np.array(M), np.array(C, float)


def covariates(r):
    """instrument state of one transit, decoded as probe 6 found (xp_epoch/phase0/probe6_report.txt):
    transit_id bits 12-14 = CCD row (1..7), bit 15 = field of view; plus gates, across-scan window centres and window
    class. NaN where a value is missing."""
    def num(x):
        try: return float(x) if x is not None and np.isfinite(float(x)) else np.nan
        except Exception: return np.nan
    tid = getattr(r, "transit_id", None)
    if tid is None or not np.isfinite(num(tid)): row = fov = np.nan
    else: tid = int(tid); row = float((tid >> 12) & 7); fov = float((tid >> 15) & 1)
    return [fov, row, num(getattr(r, "bp_gate", None)), num(getattr(r, "rp_gate", None)),
            num(getattr(r, "bp_ac_window_centre", None)), num(getattr(r, "rp_ac_window_centre", None)),
            num(getattr(r, "window_class", None))]


def design(C, band):
    """per-transit design matrix for one band (0 = BP, 1 = RP): intercept, field of view, CCD row (one-hot, row 1
    dropped), across-scan window centre (linear and quadratic, scaled). Gate and window class are left out: the
    satellite sets them from the star's brightness at each transit, so they could absorb a real change.
    Columns that do not vary for this source are dropped. Missing values become the source median."""
    fov, row, gb, gr, ab, ar, wc = [C[:, i].copy() for i in range(7)]
    g = gb if band == 0 else gr; a = ab if band == 0 else ar
    for v in (fov, row, g, a, wc):
        v[~np.isfinite(v)] = np.nanmedian(v) if np.isfinite(v).any() else 0.0
    a = (a - 1000.0) / 1000.0
    cols = [np.ones(len(C)), fov] + [(row == k).astype(float) for k in range(2, 8)] + [a, a ** 2]
    D = np.column_stack(cols)
    keepc = [0] + [j for j in range(1, D.shape[1]) if np.ptp(D[:, j]) > 0]
    return D[:, keepc]


def detrend(s, C, ridge=1.0):
    """remove from each sample's normalised flux the part explained by the instrument state (ridge least squares with
    one 5-sigma clipping pass, fitted separately for BP and RP). Returns residuals and the number of fitted parameters."""
    u = np.full_like(s, np.nan); p = 0
    for band, sl in ((0, slice(0, NS)), (1, slice(NS, 2 * NS))):
        D = design(C, band); p = max(p, D.shape[1])
        Y = s[:, sl]
        for j in range(Y.shape[1]):
            y = Y[:, j]; ok = np.isfinite(y)
            if ok.sum() < D.shape[1] + 5: continue
            w = ok.copy()
            for _ in range(2):
                A = D[w]; lam = ridge * np.eye(D.shape[1]); lam[0, 0] = 0
                beta = np.linalg.solve(A.T @ A + lam, A.T @ y[w])
                res = y - D @ beta
                sc = 1.4826 * np.nanmedian(np.abs(res[ok] - np.nanmedian(res[ok])))
                w = ok & (np.abs(res) < 5 * sc) if sc > 0 else ok
            u[:, j + sl.start] = np.where(ok, res, np.nan)
    return u, p


def trend_stat(x, t, deg=3):
    """variance explained by a smooth function of time (Legendre polynomial of degree `deg` over the baseline) in units
    of the robust residual variance; about chi2 with `deg` degrees of freedom for white noise."""
    ok = np.isfinite(x) & np.isfinite(t)
    if ok.sum() < 3 * deg + 5: return np.nan
    x, t = x[ok], t[ok]
    z = 2 * (t - t.min()) / max(np.ptp(t), 1e-9) - 1
    V = np.polynomial.legendre.legvander(z, deg)
    beta, *_ = np.linalg.lstsq(V, x, rcond=None)
    fit = V @ beta; res = x - fit
    sc = 1.4826 * np.median(np.abs(res - np.median(res)))
    if not sc > 0: return np.nan
    return float(np.sum((fit - np.mean(x)) ** 2) / sc ** 2)


def normalise(F, E, M, keep=None):
    """joint normalisation: divide each transit by its summed BP+RP flux over the samples in `keep` (the same samples for
    every transit, so a masked sample cannot shift a transit's scale); removes brightness, keeps the colour.
    Masked samples and samples outside `keep` are NaN."""
    if keep is None: keep = np.ones(F.shape[1], bool)
    bad = M | ~keep[None, :]
    Fm = np.where(bad, np.nan, F); Em = np.where(bad, np.nan, E)
    tot = np.nansum(Fm, axis=1, keepdims=True)
    tot[~(tot > 0)] = np.nan
    return Fm / tot, Em / tot


def windows():
    """sliding windows of WIN samples inside each band: list of (start, stop) on the 120-sample axis."""
    out = []
    for off in (0, NS):
        for s in range(0, NS - WIN + 1):
            out.append((off + s, off + s + WIN))
    return out
WINDOWS = windows()


def mad(x, axis=None):
    med = np.nanmedian(x, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(x - med), axis=axis)


def _prepare(t, F, E, M, C, corr, min_transits):
    """shared transit and sample selection: transits with >= 100 usable samples, samples present in 90% of them,
    transits with all of those samples (and, when given, a scan correction). Returns the kept arrays or None."""
    if C is None: C = np.full((len(t), 7), np.nan)
    if corr is None: corr = np.zeros(F.shape)
    ok = (np.sum(~M, axis=1) >= 100) & np.isfinite(corr).any(axis=1)
    t, F, E, M, C, corr = t[ok], F[ok], E[ok], M[ok], C[ok], corr[ok]
    if len(t) < min_transits: return None
    keep = np.mean(~M, axis=0) >= 0.9                  # samples unmasked in at least 90% of transits
    full = ~np.any(M[:, keep], axis=1)                 # transits with every one of those samples present
    t, F, E, M, C, corr = t[full], F[full], E[full], M[full], C[full], corr[full]
    if len(t) < min_transits or keep.sum() < 60: return None
    s, e = normalise(F, E, M, keep)
    good = np.isfinite(s).any(axis=1)
    if good.sum() < min_transits: return None
    return t[good], F[good], E[good], M[good], C[good], corr[good], s[good], e[good], keep


def ref_residuals(arr, min_transits=15):
    """for a reference (non-variable) star: observation times and fractional residual spectra s / median(s) - 1
    (an instrument response change is multiplicative, so fractional residuals transfer between stars of any shape)."""
    t, F, E, M, C = arr
    P = _prepare(t, F, E, M, C, None, min_transits)
    if P is None: return None
    t, _, _, _, _, _, s, _, _ = P
    med = np.nanmedian(s, axis=0)
    with np.errstate(all="ignore"):
        r = s / med - 1
    r[:, ~(med > 0)] = np.nan
    return t, r


def scan_correction(t, ref_t, ref_res, ref_col, ref_owner, colour, owner, dt=0.01, dc=0.3, nmin=5):
    """per transit of a target star: the median residual spectrum of reference stars observed in the same scan
    (|time difference| < dt days) with |BP-RP difference| < dc, the target itself excluded. If fewer than nmin such
    stars, all same-scan references are used; if still fewer, the row is NaN (that transit is dropped)."""
    out = np.full((len(t), ref_res.shape[1] if len(ref_res) else 2 * NS), np.nan)
    if not len(ref_t): return out
    other = ref_owner != owner
    near_c = np.abs(ref_col - colour) < dc
    for i, ti in enumerate(t):
        same = other & (np.abs(ref_t - ti) < dt)
        sel = same & near_c
        if sel.sum() < nmin: sel = same
        if sel.sum() >= nmin:
            with np.errstate(all="ignore"):
                row = np.nanmedian(ref_res[sel], axis=0)
            row[np.sum(np.isfinite(ref_res[sel]), axis=0) < nmin] = np.nan   # every sample needs nmin references
            out[i] = row
    return out


def stats(t, F, E, M, C=None, corr=None, min_transits=15):
    """per-source statistics (dict) or None.
    shape75: 75th percentile over transits of the per-transit reduced chi2 of the normalised spectrum about the
             per-sample median spectrum (robust to a few bad transits, sensitive to sustained changes).
    R[w]:    for each sliding window w, robust scatter (1.4826 MAD over transits) of the normalised window flux divided by
             the median propagated window error. About 1 for pure noise.
    flux_R:  the same ratio for the total unmasked BP+RP flux (an XP-internal brightness-flatness check).
    colour_R: the same ratio for the BP/RP flux ratio."""
    P = _prepare(t, F, E, M, C, corr, min_transits)
    if P is None: return None
    t, F, E, M, C, corr, s, e, keep = P
    with np.errstate(all="ignore"):
        s = s / (1 + corr); e = e / (1 + corr)         # remove what same-scan neighbours did (corr 0: no correction)
    s[~np.isfinite(corr)] = np.nan                     # samples without reference cover drop out like masked ones
    mean_spec = np.nanmedian(s, axis=0)
    u, p = detrend(s - mean_spec, C)                   # residual spectra after the instrument model
    dof = np.sqrt(len(t) / max(len(t) - p, 1))
    z2 = (u / e) ** 2
    nk = np.sum(np.isfinite(z2), axis=1)
    chi = np.nansum(z2, axis=1) / np.maximum(nk, 1)
    R = np.full(len(WINDOWS), np.nan); T = np.full(len(WINDOWS), np.nan)
    for i, (a, b) in enumerate(WINDOWS):
        A = np.nansum(u[:, a:b], axis=1)
        sig = np.sqrt(np.nansum(e[:, a:b] ** 2, axis=1))
        full = np.all(np.isfinite(u[:, a:b]), axis=1)
        if full.sum() >= min_transits:
            R[i] = dof * mad(A[full]) / np.median(sig[full])
            T[i] = trend_stat(A[full], t[full])
    Fm = np.where(M | ~keep[None, :], np.nan, F); Em = np.where(M | ~keep[None, :], np.nan, E)
    tot = np.nansum(Fm, axis=1); tot_e = np.sqrt(np.nansum(Em ** 2, axis=1))
    bp = np.nansum(Fm[:, :NS], axis=1); rp = np.nansum(Fm[:, NS:], axis=1)
    bpe = np.sqrt(np.nansum(Em[:, :NS] ** 2, axis=1)); rpe = np.sqrt(np.nansum(Em[:, NS:] ** 2, axis=1))
    col = bp / rp; col_e = col * np.sqrt((bpe / bp) ** 2 + (rpe / rp) ** 2)
    return dict(n_transits=len(t), shape75=float(np.percentile(chi, 75)), R=R, T=T,
                flux_R=float(mad(tot) / np.median(tot_e)), colour_R=float(mad(col) / np.median(col_e)),
                mean_spec=mean_spec)


def inject_line(t, F, E, M, k0, amp, width=1.0, rng=None):
    """Add a time-variable emission line to real spectra: a Gaussian in sample space centred on 120-axis sample k0
    (width in samples), with integrated flux = amp x local continuum per sample, switched on for the transits after a
    random time (a step, as when a Be disc forms). Flux errors are increased for the added Poisson-like term."""
    rng = rng or np.random.default_rng(0)
    F = F.copy(); E = E.copy()
    k = np.arange(2 * NS)
    band = slice(0, NS) if k0 < NS else slice(NS, 2 * NS)
    prof = np.zeros(2 * NS); prof[band] = np.exp(-0.5 * ((k[band] - k0) / width) ** 2)
    prof /= prof.sum()
    lo, hi = int(max(k0 - 4, band.start)), int(min(k0 + 5, band.stop))
    cont = np.nanmedian(np.where(M[:, lo:hi], np.nan, F[:, lo:hi]), axis=1)
    on = t > np.quantile(t, rng.uniform(0.25, 0.75))
    add = (amp * cont)[:, None] * prof[None, :] * on[:, None]
    F += add
    with np.errstate(invalid="ignore"):
        E = np.sqrt(E ** 2 + np.clip(add, 0, None) * np.nanmedian(E ** 2 / np.clip(F, 1e-9, None)))
    return F, E
