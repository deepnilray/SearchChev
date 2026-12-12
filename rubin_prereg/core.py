"""core.py - pure functions for the Rubin alert-completeness pre-registration (no network).

Light-curve model: a Fourier series in magnitude with a free period, fitted to ZTF DR23 r-band data.
Event times come from the model's faintest / brightest phase; their uncertainties are propagated from the
fit covariance and then calibrated per class on a back-test (fit on all but the last 365 d, predict it).
Scoring (score.py) uses only the functions under "scoring" below; their constants are frozen in FROZEN.md.
"""
import numpy as np
from scipy.optimize import least_squares

# ---------------------------------------------------------------- frozen constants
W0_MJD_UTC, W1_MJD_UTC = 61394.0, 61454.0      # 2026-12-20 00:00 UTC to 2027-02-18 00:00 UTC (60 d)
TAI_MINUS_UTC_D = 37.0 / 86400.0
K_HARM = {"ECL": 12, "RR": 10, "LPV": 3, "PER": 4}
EVENT_LEVEL = 0.5                 # event = phases beyond half the excursion from the median model level
N_SIGMA_WINDOW = 3.0              # window half-width = duration/2 + 3 sigma_t
SIGMA_FLOOR_FRAC_P, SIGMA_FLOOR_D = 0.002, 60.0 / 86400.0
QUAL_SIGMA_OVER_DUR = 0.25        # qualified: calibrated sigma_t <= 0.25 x event duration
QUAL_MIN_DM = 0.10                # qualified: |predicted delta m (r)| >= 0.10 mag
MAG_LO, MAG_HI = 16.5, 20.5       # ZTF median r of every listed star
ASSOC_RADIUS_AS = 1.0             # alert DiaSource to star (position propagated to the visit epoch)
VISIT_RADIUS_DEG = 0.2            # neutral visit evidence: other objects' DiaSources within 0.2 deg
VISIT_DT_S = 30.0                 # ... with midpoints within 30 s of one another
VISIT_MIN_OBJECTS = 2             # ... from at least 2 distinct objects other than the star
MIN_SNR = 5.0                     # |psfFlux| / psfFluxErr of an associated DiaSource


# ---------------------------------------------------------------- model
def design(t, P, tref, K):
    ph = 2 * np.pi * (np.asarray(t, float) - tref) / P
    cols = [np.ones_like(ph)]
    for k in range(1, K + 1):
        cols += [np.cos(k * ph), np.sin(k * ph)]
    return np.vstack(cols).T


def model_mag(t, P, tref, c):
    return design(t, P, tref, (len(c) - 1) // 2) @ np.asarray(c, float)


def phase_curve(c, n=4000):
    ph = np.arange(n) / n
    return ph, design(ph, 1.0, 0.0, (len(c) - 1) // 2) @ np.asarray(c, float)


def linfit(t, m, e, P, tref, K):
    A = design(t, P, tref, K) / e[:, None]
    c, *_ = np.linalg.lstsq(A, m / e, rcond=None)
    return c


def pdm_theta(t, m, P, nb=40):
    """Phase-dispersion statistic: pooled within-bin variance / total variance (lower is better)."""
    idx = np.minimum((np.mod(t / P, 1.0) * nb).astype(int), nb - 1)
    n = np.bincount(idx, minlength=nb).astype(float)
    s1 = np.bincount(idx, m, nb)
    s2 = np.bincount(idx, m * m, nb)
    ok = n > 1
    within = (s2[ok] - s1[ok] ** 2 / n[ok]).sum() / (n[ok] - 1).sum()
    return within / np.var(m, ddof=1)


def period_candidates(t, m, e, cls, p_start=None):
    """Initial periods to try. ECL: LS peaks and their doubles; RR, LPV: LS peaks; PER: catalogue period."""
    from astropy.timeseries import LombScargle
    if cls == "PER" and p_start:
        return [p_start, 2 * p_start, p_start / 2]
    lo, hi = {"ECL": (0.1, 50.0), "RR": (0.2, 1.2), "LPV": (50.0, 1500.0), "PER": (0.05, 500.0)}[cls]
    T = t.max() - t.min()
    fmin, fmax = 1.0 / hi, 1.0 / lo
    nf = int(min(4e5, max(2000, (fmax - fmin) * T * 5)))
    f = np.linspace(fmin, fmax, nf)
    pw = LombScargle(t, m, e).power(f, method="fast")
    order = np.argsort(pw)[::-1]
    peaks = []
    for i in order:                    # two best peaks separated by > 1 % in frequency
        if all(abs(f[i] - g) / g > 0.01 for g in peaks):
            peaks.append(f[i])
        if len(peaks) == 2:
            break
    out = []
    for g in peaks:                    # narrow eclipses put LS power in harmonics: try k / f for ECL
        for k in ((1, 2, 3, 4) if cls == "ECL" else (1,)):
            out.append(k / g)
    return [p for p in out if p < T / 2]


def n_dips(c, frac=0.1):
    """Number of faint-side local maxima of the phase curve deeper than frac x the deepest (circular)."""
    _, y = phase_curve(c, 1000)
    ref = np.median(y)
    exc = y.max() - ref
    if exc <= 0:
        return 0
    pk = (y > np.roll(y, 1)) & (y >= np.roll(y, -1)) & (y - ref >= frac * exc)
    return int(pk.sum())


def odd_even_differ(t, m, e, P, tref, c):
    """True when, folded at 2P, the two minima that coincide at P differ in depth (> 3 sigma and > 0.02 mag):
    P is then half the true period. False when they agree or the data cannot tell (keep P)."""
    phi, dur_ph, _ = event_shape(c, "faint")
    half = max(dur_ph / 4.0, 0.005) / 2.0             # half-width in 2P phase around each minimum core
    ph2 = np.mod((t - tref) / (2.0 * P), 1.0)
    mu = []
    for centre in (phi / 2.0, phi / 2.0 + 0.5):
        d = np.abs(np.mod(ph2 - centre + 0.5, 1.0) - 0.5)
        k = d <= half
        if k.sum() < 3:
            return False
        w = 1.0 / e[k] ** 2
        mean = np.sum(w * m[k]) / np.sum(w)
        err = max(np.sqrt(1.0 / np.sum(w)), np.std(m[k], ddof=1) / np.sqrt(k.sum()))
        mu.append((mean, err))
    diff = abs(mu[0][0] - mu[1][0])
    return bool(diff > max(3.0 * np.hypot(mu[0][1], mu[1][1]), 0.02))


def choose_period(t, m, e, cands, cls):
    """Lowest phase dispersion; ties (within 3 %) go to the shortest. For ECL a single-dip fold is doubled only
    when the odd and even minima differ in depth (primary and secondary folded together); otherwise P is kept."""
    th = np.array([pdm_theta(t, m, p) for p in cands])
    best = th.min()
    P = min(p for p, x in zip(cands, th) if x <= best * 1.03)
    if cls == "ECL":
        tref = float(np.floor(t.max()))
        c = linfit(t, m, e, P, tref, K_HARM[cls])
        if n_dips(c) < 2 and odd_even_differ(t, m, e, P, tref, c):
            P = 2 * P
    return P, best


def fit_star(t, m, e, cls, p_start=None):
    """Return dict(P, tref, c, cov, chi2r, theta, n) or None. tref = last epoch (minimal extrapolation)."""
    t, m, e = (np.asarray(x, float) for x in (t, m, e))
    K = K_HARM[cls]
    if len(t) < 6 * (2 * K + 2):
        return None
    cands = period_candidates(t, m, e, cls, p_start)
    if not cands:
        return None
    P0, theta = choose_period(t, m, e, cands, cls)
    tref = float(np.floor(t.max()))
    T = t.max() - t.min()

    def chi2_at(P):
        c = linfit(t, m, e, P, tref, K)
        return np.sum(((m - model_mag(t, P, tref, c)) / e) ** 2)

    for span, npt in ((0.4, 81), (0.02, 41)):  # linear-chi2 scan: the LS grid step is 0.2 P^2 / T
        grid = P0 + np.linspace(-span, span, npt) * P0 * P0 / T
        P0 = float(grid[int(np.argmin([chi2_at(p) for p in grid]))])
    c0 = linfit(t, m, e, P0, tref, K)

    def res(x):
        return (m - model_mag(t, x[0], tref, x[1:])) / e

    dP = 0.05 * P0 * P0 / T
    r = least_squares(res, np.r_[P0, c0], x_scale="jac",
                      bounds=(np.r_[P0 - dP, np.full(len(c0), -np.inf)], np.r_[P0 + dP, np.full(len(c0), np.inf)]))
    n, p = len(t), len(r.x)
    chi2r = 2 * r.cost / (n - p)
    J = r.jac
    try:
        cov = np.linalg.inv(J.T @ J) * max(1.0, chi2r)
    except np.linalg.LinAlgError:
        return None
    return dict(P=float(r.x[0]), tref=tref, c=r.x[1:], cov=cov, chi2r=float(chi2r), theta=float(theta), n=n)


# ---------------------------------------------------------------- events
def _extreme_phase(c, kind, around=None):
    """Phase of the faintest ('faint') or brightest ('bright') model point, parabola-refined."""
    K = (len(c) - 1) // 2
    if around is None:
        ph = np.arange(4000) / 4000
    else:
        ph = around + np.linspace(-0.02, 0.02, 801)
    y = design(ph, 1.0, 0.0, K) @ c
    y = y if kind == "faint" else -y
    i = int(np.argmax(y))
    if 0 < i < len(ph) - 1:
        y0, y1, y2 = y[i - 1], y[i], y[i + 1]
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        return float(ph[i] + d * (ph[1] - ph[0]))
    return float(ph[i])


def event_shape(c, kind):
    """(phase of extreme, duration in phase, delta m at extreme vs median model level)."""
    ph, y = phase_curve(c)
    ref = np.median(y)
    if kind == "faint":
        exc = y.max() - ref
        inside = y > ref + EVENT_LEVEL * exc
        dm = exc
    else:
        exc = ref - y.min()
        inside = y < ref - EVENT_LEVEL * exc
        dm = -exc
    phi = _extreme_phase(c, kind)
    i0 = int(round(phi * len(ph))) % len(ph)
    if not inside[i0] or exc <= 0:
        return phi, 0.0, float(dm)
    n = len(ph)
    w = 1
    while w < n and inside[(i0 + w) % n]:
        w += 1
    v = 1
    while v < n and inside[(i0 - v) % n]:
        v += 1
    return phi, (w + v - 1) / n, float(dm)


def event_grad(fit, kind, phi0):
    """phi* of the extreme and d phi* / d c (numerical, central differences)."""
    c, cov = fit["c"], fit["cov"]
    phi = _extreme_phase(c, kind, around=phi0)
    g = np.zeros(len(c))
    for i in range(len(c)):
        v = cov[i + 1, i + 1]
        h = 1e-3 * np.sqrt(v) if v > 0 else 1e-9
        cp, cm = c.copy(), c.copy()
        cp[i] += h
        cm[i] -= h
        g[i] = (_extreme_phase(cp, kind, around=phi0) - _extreme_phase(cm, kind, around=phi0)) / (2 * h)
    return phi, g


def event_time_sigma(fit, kind, ncyc, phi0, grad=None):
    """t_event = tref + (phi* + ncyc) P and its 1-sigma from the fit covariance (params P, c_0..c_2K).
    ncyc may be an array."""
    phi, gc = grad if grad is not None else event_grad(fit, kind, phi0)
    P, cov = fit["P"], fit["cov"]
    n = np.asarray(ncyc, float)
    t = fit["tref"] + (phi + n) * P
    a = phi + n                                    # d t / d P
    b = P * gc                                     # d t / d c
    var = a * a * cov[0, 0] + 2 * a * (cov[0, 1:] @ b) + b @ cov[1:, 1:] @ b
    s = np.sqrt(np.maximum(var, 0.0))
    return (float(t), float(s)) if np.ndim(ncyc) == 0 else (t, s)


def helio_to_geo_utc(t_hel, ra, dec):
    """ZTF hmjd (heliocentric, UTC) -> geocentric MJD UTC at Cerro Pachon (one fixed-point step)."""
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    loc = EarthLocation.from_geodetic(-70.7494 * u.deg, -30.2444 * u.deg, 2663 * u.m)
    sc = SkyCoord(ra * u.deg, dec * u.deg)
    t = np.atleast_1d(np.asarray(t_hel, float))
    tg = t.copy()
    for _ in range(2):
        ltt = Time(tg, format="mjd", scale="utc", location=loc).light_travel_time(sc, "heliocentric").to_value(u.day)
        tg = t - ltt
    return tg if np.ndim(t_hel) else float(tg[0])


def events_in_window(fit, kind, ra, dec, w0=W0_MJD_UTC, w1=W1_MJD_UTC, calib=1.0):
    """All events of one kind whose window meets [w0, w1]; times in geocentric MJD TAI."""
    P = fit["P"]
    phi, dur_ph, dm = event_shape(fit["c"], kind)
    dur = dur_ph * P
    n_lo = int(np.floor((w0 - 0.5 - fit["tref"]) / P - phi)) - 1
    n_hi = int(np.ceil((w1 + 0.5 - fit["tref"]) / P - phi)) + 1
    n = np.arange(n_lo, n_hi + 1)
    grad = event_grad(fit, kind, phi)
    t_hel, s = event_time_sigma(fit, kind, n, phi, grad=grad)
    s_cal = calib * np.hypot(s, max(SIGMA_FLOOR_FRAC_P * P, SIGMA_FLOOR_D))
    tc = helio_to_geo_utc(t_hel, ra, dec) + TAI_MINUS_UTC_D
    half = dur / 2 + N_SIGMA_WINDOW * s_cal
    keep = (tc + half >= w0 + TAI_MINUS_UTC_D) & (tc - half <= w1 + TAI_MINUS_UTC_D)
    out = []
    for i in np.flatnonzero(keep):
        out.append(dict(kind=kind, ncyc=int(n[i]), t_center_tai=float(tc[i]), sigma_t_raw_d=float(s[i]),
                        sigma_t_d=float(s_cal[i]), duration_d=dur, t_lo_tai=float(tc[i] - half[i]),
                        t_hi_tai=float(tc[i] + half[i]), dm_r=dm, expected_sign=-1 if kind == "faint" else 1,
                        qualified=bool(dur > 0 and s_cal[i] <= QUAL_SIGMA_OVER_DUR * dur and abs(dm) >= QUAL_MIN_DM)))
    return out


def backtest_z(t, m, e, cls, p_start=None, hold_d=730.0, test_d=365.0):
    """Fit on t < t_end - hold_d, then fit a pure time shift of that model to the last test_d days (an
    extrapolation of 1-2 yr, like the real predictions). z = shift / sqrt(sigma_pred^2 + sigma_shift^2) at the
    test median time. None if not testable or if the shift is unconstrained (minimum on the grid edge)."""
    t, m, e = (np.asarray(x, float) for x in (t, m, e))
    cut = t.max() - hold_d
    a, b = t < cut, t >= t.max() - test_d
    if a.sum() < 6 * (2 * K_HARM[cls] + 2) or b.sum() < 20:
        return None
    f = fit_star(t[a], m[a], e[a], cls, p_start)
    if f is None:
        return None
    kind = "faint" if cls == "ECL" else "bright"
    phi, _, _ = event_shape(f["c"], kind)
    tm = np.median(t[b])
    ncyc = int(round((tm - f["tref"]) / f["P"] - phi))
    _, s_pred = event_time_sigma(f, kind, ncyc, phi)
    s_pred = np.hypot(s_pred, max(SIGMA_FLOOR_FRAC_P * f["P"], SIGMA_FLOOR_D))
    P = f["P"]
    tb, mb, eb = t[b], m[b], e[b]

    def chi(d):                        # free zero-point offset, model shape and period fixed
        r = mb - model_mag(tb - d, P, f["tref"], f["c"])
        mu = np.average(r, weights=1 / eb ** 2)
        return np.sum(((r - mu) / eb) ** 2)

    grid = np.linspace(-0.5 * P, 0.5 * P, 401)
    cs = np.array([chi(d) for d in grid])
    i = int(np.argmin(cs))
    fine = grid[i] + np.linspace(-P / 400, P / 400, 81)
    cf = np.array([chi(d) for d in fine])
    j = int(np.argmin(cf))
    d0 = fine[j]
    h = fine[1] - fine[0]
    if not (0 < j < len(fine) - 1):
        return None
    curv = (cf[j - 1] - 2 * cf[j] + cf[j + 1]) / h ** 2
    if not curv > 0:
        return None
    chi2r = cf[j] / max(1, len(tb) - 2)
    s_shift = np.sqrt(2.0 / curv * max(1.0, chi2r))
    return dict(z=float(d0 / np.hypot(s_pred, s_shift)), shift_d=float(d0), sigma_pred_d=float(s_pred),
                sigma_shift_d=float(s_shift), P=P, n_fit=int(a.sum()), n_hold=int(b.sum()))


def calibration_factor(z):
    """Per-class inflation of sigma_t so that 90 % of back-test |z| fall inside 1.645 sigma (never < 1)."""
    z = np.abs(np.asarray([x for x in z if np.isfinite(x)], float))
    if len(z) < 20:
        return float("nan")
    return float(max(1.0, np.quantile(z, 0.9) / 1.645))


# ---------------------------------------------------------------- scoring
def sep_arcsec(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600.0


def propagate(ra, dec, pmra, pmdec, ref_epoch_jyear, mjd):
    """Linear proper-motion propagation (mas/yr; pmra includes cos dec)."""
    dt = (2000.0 + (mjd - 51544.5) / 365.25) - ref_epoch_jyear
    pmra = 0.0 if not np.isfinite(pmra) else pmra
    pmdec = 0.0 if not np.isfinite(pmdec) else pmdec
    return (ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt / 3.6e6)


def associated(star, src):
    """Boolean mask of DiaSources (DataFrame: ra, dec, mjd_tai, flux, flux_err) associated with the star."""
    if len(src) == 0:
        return np.zeros(0, bool)
    ra, de = propagate(star["ra"], star["dec"], star.get("pmra", 0.0), star.get("pmdec", 0.0),
                       star.get("ref_epoch", 2017.5), src["mjd_tai"].to_numpy())
    snr = np.abs(src["flux"].to_numpy()) / src["flux_err"].to_numpy()
    return (sep_arcsec(ra, de, src["ra"].to_numpy(), src["dec"].to_numpy()) <= ASSOC_RADIUS_AS) & (snr >= MIN_SNR)


def visit_times(other):
    """Neutral visit evidence: times where >= VISIT_MIN_OBJECTS distinct other objects have DiaSources
    within VISIT_DT_S of one another. `other`: DataFrame (object_id, mjd_tai) already cut to the
    VISIT_RADIUS_DEG cone and with the star's own associated sources removed."""
    if len(other) == 0:
        return np.array([])
    o = other.sort_values("mjd_tai")
    t = o["mjd_tai"].to_numpy()
    ids = o["object_id"].to_numpy()
    gap = VISIT_DT_S / 86400.0
    out, i = [], 0
    while i < len(t):
        j = i
        while j + 1 < len(t) and t[j + 1] - t[i] <= gap:
            j += 1
        if len(set(ids[i:j + 1])) >= VISIT_MIN_OBJECTS:
            out.append(float(np.median(t[i:j + 1])))
        i = j + 1
    return np.array(out)


def score_event(ev, star_src, visits):
    """Return (observed, caught) for one event. star_src: the star's associated DiaSources."""
    lo, hi = ev["t_lo_tai"], ev["t_hi_tai"]
    observed = bool(np.any((visits >= lo) & (visits <= hi)))
    if len(star_src):
        t = star_src["mjd_tai"].to_numpy()
        s = np.sign(star_src["flux"].to_numpy())
        caught = bool(np.any((t >= lo) & (t <= hi) & (s == ev["expected_sign"])))
    else:
        caught = False
    return observed, caught


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, c - h), min(1.0, c + h))


def finalize_events(ev, calib):
    """Apply the per-class calibration factor (dict cls -> f) to raw sigmas; recompute windows and the
    qualified flag; keep only events whose window meets the scoring window. ev: DataFrame from build."""
    ev = ev.copy()
    P = ev["P"].to_numpy()
    f = ev["cls"].map(calib).astype(float).to_numpy()
    floor = np.maximum(SIGMA_FLOOR_FRAC_P * P, SIGMA_FLOOR_D)
    ev["calib"] = f
    ev["sigma_t_d"] = f * np.hypot(ev["sigma_t_raw_d"].to_numpy(), floor)
    half = ev["duration_d"].to_numpy() / 2 + N_SIGMA_WINDOW * ev["sigma_t_d"].to_numpy()
    ev["t_lo_tai"] = ev["t_center_tai"] - half
    ev["t_hi_tai"] = ev["t_center_tai"] + half
    w0, w1 = W0_MJD_UTC + TAI_MINUS_UTC_D, W1_MJD_UTC + TAI_MINUS_UTC_D
    ev = ev[(ev["t_hi_tai"] >= w0) & (ev["t_lo_tai"] <= w1)].copy()
    ev["t_lo_tai"] = ev["t_lo_tai"].clip(lower=w0)          # scoring only inside the window
    ev["t_hi_tai"] = ev["t_hi_tai"].clip(upper=w1)
    ev["qualified"] = ((ev["duration_d"] > 0) & np.isfinite(ev["sigma_t_d"])
                       & (ev["sigma_t_d"] <= QUAL_SIGMA_OVER_DUR * ev["duration_d"])
                       & (ev["dm_r"].abs() >= QUAL_MIN_DM)
                       & ev["median_r"].between(MAG_LO, MAG_HI))
    return ev


def predict_mag(coef, P, tref_hmjd, mjd_tai, ra, dec):
    """Predicted ZTF-system magnitude at a geocentric MJD TAI (inverse of the time conversion)."""
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    loc = EarthLocation.from_geodetic(-70.7494 * u.deg, -30.2444 * u.deg, 2663 * u.m)
    t_utc = np.atleast_1d(np.asarray(mjd_tai, float)) - TAI_MINUS_UTC_D
    ltt = Time(t_utc, format="mjd", scale="utc", location=loc).light_travel_time(
        SkyCoord(ra * u.deg, dec * u.deg), "heliocentric").to_value(u.day)
    return model_mag(t_utc + ltt, P, tref_hmjd, np.asarray(coef, float))
