"""Lunar-alias rule for every SearchChev period detector (EXHAUSTIVE.md log, deviations 1 and 2).

Deviation 2 (12 Dec 2026, Deepnil), preregistered before any channel runs on new data:
  HARD windows   periods within TOL (0.5%) of 1.0351 d = 1/(1 - 1/29.530589) and 0.9673 d = 1/(1 + 1/29.530589)
                 (the lunar-synodic aliases of one day) and of the lunar month 29.530589 d: always rejected.
  HARMONIC       periods within TOL of P/2, P/3, 2P, 3P of those three: flagged LUNAR_HARMONIC and kept, unless the
                 light curve's residual variance correlates with lunar illumination: Spearman rho >= R_MIN and
                 p < P_MAX between the squared residuals from the phase-folded median model at that period and the
                 Moon's illuminated fraction, on >= N_MIN points.  Then LUNAR_HARMONIC_REJECTED.  When photometric
                 errors are given, residuals are divided by them first, so that the sky noise a faint star already
                 reports under moonlight does not count against it; only scatter beyond the stated errors does.
  Why the split: the 0.345 d window (1.0351/3) overlaps real RRc and delta Scuti periods.
Times must be MJD (UTC or TT; the Moon's phase changes by < 0.001 between them); times above 2,000,000 are taken as
JD and converted.  Gaia epoch times are
BJD(TCB) - 2455197.5, so MJD = t + GAIA_MJD_OFFSET.  Lunar phase is the mean synodic phase from the mean new moon of
2000 Jan 6.76 UT; the true phase differs by up to about half a day, which shifts the illuminated fraction by < 0.07.
dr4bulk/dr4bulk.py holds a byte-for-byte copy of the block between the COPY markers (checked by exhaustive/tests)."""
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
