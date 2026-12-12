"""Channel 7: detached eclipsing binaries that Lomb-Scargle and channel 1's coarse eclipse search miss.

Channel 1 dropped stars below an IQR/error cut before any eclipse test and ran a box search on at most 5000 trial periods
between 0.5 and 30 d. Narrow or shallow eclipses leave the IQR unchanged and need a much finer period grid, so here:
  1. prefilter on faint outliers (eclipses), not on scatter;
  2. box least squares on a grid fine enough that the phase error over the whole baseline stays below a third of the
     shortest duration, periods 0.2-150 d (longer periods belong to channel 9);
  3. rule: box S/N >= threshold set on dev-tile constant stars, eclipse points on >= MIN_NIGHTS nights, no alias,
     duration < MAX_QDUR of the period.
"""
import numpy as np
from common import clean, is_alias, lunar_verdict

PMIN, PMAX = 0.2, 150.0
DURATIONS = np.array([0.04, 0.08, 0.16, 0.32])     # days
PHASE_TOL = 2.0                                    # grid step keeps phase drift over the baseline <= min duration / 2
MAX_FREQ = 2_000_000                               # hard cap on trial frequencies (very long baselines)
FAINT_K = 3.0                                      # faint outlier: m - median > FAINT_K * max(robust sigma, median error)
MIN_FAINT, MIN_FAINT_NIGHTS = 3, 2
FAINT_OVER_BRIGHT = 1.5
MIN_NIGHTS = 3                                     # distinct nights with in-eclipse points
MIN_IN = 4                                         # in-eclipse points
MAX_QDUR = 0.2                                     # duration / period


def prefilter(t, m, e):
    """True if the light curve has eclipse-like faint outliers. Cheap, run on every target."""
    t, m, e = clean(t, m, e)
    if len(t) < 60:
        return False
    med = np.median(m)
    sig = max(1.4826 * np.median(np.abs(m - med)), float(np.median(e)))
    faint = (m - med) > FAINT_K * sig
    bright = (med - m) > FAINT_K * sig
    nf = int(faint.sum())
    if nf < MIN_FAINT or len(np.unique(np.floor(t[faint]))) < MIN_FAINT_NIGHTS:
        return False
    return nf >= FAINT_OVER_BRIGHT * max(int(bright.sum()), 1) or int(bright.sum()) == 0


def frequency_grid(span):
    fmin, fmax = 1.0 / PMAX, 1.0 / PMIN
    ratio = 1.0 + DURATIONS.min() / (PHASE_TOL * max(span, 1.0))
    n = int(np.ceil(np.log(fmax / fmin) / np.log(ratio)))
    n = min(n, MAX_FREQ)
    return np.geomspace(fmin, fmax, n)


def bls(t, m, e):
    """Best box on the fine grid. Returns dict of the best peak, or None for too few points."""
    from astropy.timeseries import BoxLeastSquares
    t, m, e = clean(t, m, e)
    if len(t) < 60:
        return None
    y = -(m - np.median(m))                       # eclipses are positive dips in y after the sign flip
    f = frequency_grid(t.max() - t.min())
    periods_all = np.sort(1.0 / f)
    model = BoxLeastSquares(t, y, dy=e)
    best = None
    for d in DURATIONS:                           # each duration only on periods it can fit (dur < MAX_QDUR * P)
        periods = periods_all[periods_all > d / MAX_QDUR]
        if len(periods) == 0:
            continue
        r = model.power(periods, [d], objective="snr")
        good = np.asarray(r.depth) > 0            # only dimmings
        if not good.any():
            continue
        i = int(np.argmax(np.where(good, r.power, -np.inf)))
        if best is None or r.power[i] > best[0]:
            best = (float(r.power[i]), float(r.period[i]), float(r.duration[i]), float(r.transit_time[i]),
                    float(r.depth[i]))
    if best is None:
        return dict(period=np.nan, duration=np.nan, t0=np.nan, snr=0.0, depth=0.0, n_in=0, nights_in=0, n_freq=len(f))
    snr, P, dur, t0, depth = best
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    inn = np.abs(ph) < 0.5 * dur
    lun, lt = lunar_verdict(P, t, m, e)              # deviation 2: harmonic windows tested on this light curve
    return dict(period=P, duration=dur, t0=t0, snr=snr, depth=depth,
                n_in=int(inn.sum()), nights_in=int(len(np.unique(np.floor(t[inn])))), n_freq=len(f),
                lunar=lun, lunar_rho=lt.get("lunar_rho", np.nan), lunar_p=lt.get("lunar_p", np.nan))


def passes(res, snr_thr):
    if res is None or "error" in res or not np.isfinite(res.get("period", np.nan)):
        return False
    return bool(res["snr"] >= snr_thr and res["n_in"] >= MIN_IN and res["nights_in"] >= MIN_NIGHTS
                and res["duration"] < MAX_QDUR * res["period"] and not is_alias(res["period"]) and res.get("lunar", "") != "LUNAR_HARMONIC_REJECTED")


def period_match(found, true, tol=0.01):
    return any(abs(found - k * true) / (k * true) < tol for k in (1.0, 0.5, 2.0))


def inject(t, m, rng):
    """Box eclipse added in magnitudes. Returns new m and the injected parameters."""
    P = float(np.exp(rng.uniform(np.log(0.3), np.log(PMAX))))
    dur = float(min(np.exp(rng.uniform(np.log(0.04), np.log(0.5))), 0.15 * P))
    D = float(np.exp(rng.uniform(np.log(0.03), np.log(0.6))))
    t0 = float(rng.uniform(0, P))
    ph = ((np.asarray(t) - t0 + 0.5 * P) % P) - 0.5 * P
    m2 = np.asarray(m, float) + np.where(np.abs(ph) < 0.5 * dur, D, 0.0)
    return m2, dict(inj_period=P, inj_duration=dur, inj_depth=D, inj_t0=t0)
