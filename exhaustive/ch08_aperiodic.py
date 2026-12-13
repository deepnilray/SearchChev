"""Channel 8: aperiodic variability (dippers, outbursts, YSO/accretion variability, slow trends, single events).

Five frozen non-periodic statistics per ZTF r light curve (errors with ERR_FLOOR in quadrature):
  log_chi2   log10 reduced chi2 about the median                  (excess variance)
  stetson_j  Welch-Stetson J over pairs of points < PAIR_DT apart   (correlated on short times)
  neg_log_vn -log10 von Neumann ratio                               (smooth, correlated over time)
  abs_skew   |skewness|                                             (one-sided events: dips, outbursts)
  neg_runs_z -(Wald-Wolfowitz runs z) above/below the median        (long excursions, trends)
Each is turned into a robust z against dev-tile constant stars in the same 0.5-mag bin of median r. Threshold: the
(1 - FPR_TARGET) quantile of the dev constants' scores, frozen before any sealed tile is read.

Version 2 (13 Dec 2026, after the first pilot stopped at its gate: dips 8%, outbursts 12%, known classes 35%). The
whole-light-curve statistics barely move for an event lasting a few nights out of ~1000. Two event statistics are added:
  dip_ev     largest one-sided (fainter) sum of nightly z over any window of WINDOWS days, divided by sqrt(nights)
  burst_ev   the same for brighter excursions
Nightly z: weighted nightly mean residual about the median over its error, rescaled by the robust night-to-night scatter
of those z (floor 1), so nights shifted together by systematics or red noise do not inflate it.
score = max(second-largest z of the five whole-light-curve statistics, z of dip_ev, z of burst_ev). The pilot gates
(PILOT_GATES.md) are unchanged.

Version 3 (13 Dec 2026, after the version-2 re-pilot, run 49075285401, stopped: dips 14%, outbursts 30%, known 0/39,
false alarms 0.08%). The frozen threshold was 33 robust sigma, set by single bad nights: one night of bad photometry
gives a huge 1-day window sum in a constant star, so the 0.1% tail of dev constants sat far above any real event and
also above the whole-light-curve statistics of real variables. Two changes:
  dip_ev / burst_ev  now the largest sqrt(k) x min(nightly z) over k = 2, 3, 5, 8 consecutive observed nights spanning
                     at most MAX_SPAN days: an event must be seen on at least 2 nights, so one bad night cannot make it.
                     Single-night events are below this channel's limit (stated in EXHAUSTIVE.md).
  score              each of the three components (second-largest whole-light-curve z, dip z, burst z) is turned into
                     its exceedance probability among all dev constants, and score = -log10(smallest of the three).
                     Each component is then judged against its own tail, instead of one heavy tail setting the bar
                     for all. The threshold is still the (1 - FPR_TARGET) quantile of dev-constant scores.
"""
import numpy as np
from common import clean

VERSION = 3
BASE_STATS = ["log_chi2", "stetson_j", "neg_log_vn", "abs_skew", "neg_runs_z"]
EVENT_STATS = ["dip_ev", "burst_ev"]
STATS = BASE_STATS + EVENT_STATS
RUN_NIGHTS = (2, 3, 5, 8)   # consecutive observed nights
MAX_SPAN = 30.0            # days, first to last night of a run
COMPONENTS = ["base2", "dip_ev", "burst_ev"]
TAIL_Q = 0.98              # exceedance below this quantile from a grid, above it from the exact dev values
MIN_NIGHTS_EV = 20
PAIR_DT = 0.1            # days
MIN_PAIRS = 10
MAG_EDGES = np.arange(12.0, 21.51, 0.5)
MIN_PER_BIN = 50
FPR_TARGET = 0.001


def stats(t, m, e):
    t, m, e = clean(t, m, e)
    n = len(t)
    if n < 60:
        return None
    med = np.median(m)
    r = (m - med) / e
    out = dict(med_mag=float(med), n=int(n))
    out["log_chi2"] = float(np.log10(np.sum(r ** 2) / (n - 1) + 1e-12))
    d = np.sqrt(n / (n - 1)) * (m - np.mean(m)) / e
    k = np.where(np.diff(t) < PAIR_DT)[0]
    if len(k) >= MIN_PAIRS:
        p = d[k] * d[k + 1]
        out["stetson_j"] = float(np.mean(np.sign(p) * np.sqrt(np.abs(p))))
    else:
        out["stetson_j"] = np.nan
    var = np.var(m)
    out["neg_log_vn"] = float(-np.log10(np.mean(np.diff(m) ** 2) / (var + 1e-12) + 1e-12))
    sd = np.std(m)
    out["abs_skew"] = float(abs(np.mean((m - np.mean(m)) ** 3) / (sd ** 3 + 1e-12)))
    s = m > med
    n1, n2 = int(s.sum()), int((~s).sum())
    if n1 > 0 and n2 > 0:
        runs = 1 + int(np.sum(s[1:] != s[:-1]))
        mu = 2.0 * n1 * n2 / (n1 + n2) + 1
        v = 2.0 * n1 * n2 * (2.0 * n1 * n2 - n1 - n2) / ((n1 + n2) ** 2 * (n1 + n2 - 1))
        out["neg_runs_z"] = float(-(runs - mu) / np.sqrt(v)) if v > 0 else np.nan
    else:
        out["neg_runs_z"] = np.nan
    out["dip_ev"], out["burst_ev"] = event_stats(t, m, e)
    return out


def event_stats(t, m, e):
    """(dip_ev, burst_ev) on cleaned arrays; NaN with fewer than MIN_NIGHTS_EV nights. Version 3: largest
    sqrt(k) * min(nightly z) over runs of k consecutive observed nights spanning at most MAX_SPAN days."""
    nights, inv = np.unique(np.floor(t), return_inverse=True)
    if len(nights) < MIN_NIGHTS_EV:
        return np.nan, np.nan
    w = 1.0 / e ** 2
    sw = np.bincount(inv, w)
    mu = np.bincount(inv, w * (m - np.median(m))) / sw
    z0 = mu * np.sqrt(sw)
    c = np.median(z0)
    s = max(1.4826 * float(np.median(np.abs(z0 - c))), 1.0)
    z = (z0 - c) / s
    dip = burst = -np.inf
    from numpy.lib.stride_tricks import sliding_window_view as swv
    for k in RUN_NIGHTS:
        if len(z) < k:
            break
        ok = (nights[k - 1:] - nights[:len(nights) - k + 1]) <= MAX_SPAN
        if not ok.any():
            continue
        lo = swv(z, k).min(axis=1)[ok]; hi = swv(-z, k).min(axis=1)[ok]
        dip = max(dip, float(np.sqrt(k) * lo.max())); burst = max(burst, float(np.sqrt(k) * hi.max()))
    return dip, burst


def _bin_index(mag):
    return int(np.clip(np.searchsorted(MAG_EDGES, mag, side="right") - 1, 0, len(MAG_EDGES) - 2))


def reference_table(df_const):
    """Per magnitude bin: median and robust sigma of every statistic over the constants. Thin bins borrow the
    nearest bin with at least MIN_PER_BIN stars."""
    b = np.array([_bin_index(x) for x in df_const.med_mag.values])
    table = {}
    full = [i for i in range(len(MAG_EDGES) - 1) if (b == i).sum() >= MIN_PER_BIN]
    if not full:
        raise ValueError("no magnitude bin has enough constant stars")
    for i in range(len(MAG_EDGES) - 1):
        j = min(full, key=lambda x: (abs(x - i), x))
        s = df_const[b == j]
        row = {}
        for c in STATS:
            v = s[c].dropna().values
            if len(v) == 0:                       # statistic unavailable in this bin: it never contributes
                row[c] = [None, None]; continue
            med = float(np.median(v)); mad = float(1.4826 * np.median(np.abs(v - med)))
            row[c] = [med, max(mad, 1e-6)]
        table[str(i)] = dict(source_bin=int(j), n=int(len(s)), **row)
    return table


def _z(row, t, c):
    v = row.get(c, np.nan)
    ok = v is not None and np.isfinite(v) and t[c][0] is not None
    return (v - t[c][0]) / t[c][1] if ok else -np.inf


def components(row, table):
    """The three score components in robust-z units: second-largest whole-light-curve z, dip z, burst z."""
    t = table[str(_bin_index(row["med_mag"]))]
    z = np.sort(np.array([_z(row, t, c) for c in BASE_STATS], float))[::-1]
    return dict(base2=float(z[1]), dip_ev=float(_z(row, t, "dip_ev")), burst_ev=float(_z(row, t, "burst_ev")))


def tail_table(comp_rows):
    """Per component: exceedance reference from the dev constants (a quantile grid up to TAIL_Q, the exact values above).
    comp_rows: list of components() dicts. -inf (statistic unavailable) counts as the lowest value."""
    out = {}
    for c in COMPONENTS:
        v = np.sort(np.array([r[c] for r in comp_rows], float))
        v = np.where(np.isfinite(v), v, -1e9)
        q = np.linspace(0.0, TAIL_Q, int(TAIL_Q / 0.0005) + 1)
        out[c] = dict(n=int(len(v)), q=q.tolist(), grid=np.quantile(v, q).tolist(),
                      top=v[v >= np.quantile(v, TAIL_Q)].tolist())
    return out


def exceed(x, tc):
    """Fraction of dev constants with a value >= x, floored at 1 / (n + 1)."""
    n = tc["n"]; floor = 1.0 / (n + 1)
    if not np.isfinite(x):
        return 1.0
    top = np.asarray(tc["top"])
    if len(top) and x >= top[0]:
        return max(float((top >= x).sum()) / n, floor)
    # below the exact tail at least every tail value exceeds x: keeps exceed() non-increasing across the junction
    return max(1.0 - float(np.interp(x, tc["grid"], tc["q"])), len(top) / n, floor)


def score(row, table):
    """-log10 of the smallest dev-constant exceedance probability of the three components (version 3). table holds
    the magnitude-bin entries of reference_table() and, under "tails", tail_table() of the dev constants."""
    comp = components(row, table)
    return float(-np.log10(min(exceed(comp[c], table["tails"][c]) for c in COMPONENTS)))


def add_tails(table, ref_rows):
    """Attach the dev-constant tails to a reference_table() built from the same rows."""
    table["tails"] = tail_table([components(r, table) for r in ref_rows])
    return table


def threshold(scores, fpr=FPR_TARGET):
    s = np.asarray([x for x in scores if np.isfinite(x)])
    return float(np.quantile(s, 1.0 - fpr))


def periodic_flag(t, m, e, log_fap_max=-10.0):
    """Hits that are strongly periodic go back to the periodic channels; reported separately here."""
    from astropy.timeseries import LombScargle
    t, m, e = clean(t, m, e)
    ls = LombScargle(t, m, e)
    f, p = ls.autopower(minimum_frequency=1 / 200.0, maximum_frequency=20.0, samples_per_peak=5)
    i = int(np.argmax(p))
    fap = float(ls.false_alarm_probability(p[i], minimum_frequency=1 / 200.0, maximum_frequency=20.0))
    return bool(np.log10(max(fap, 1e-300)) <= log_fap_max), float(1 / f[i])


# ------------------------------------------------------------------ injections ---
def nights_covered(t, lo, hi, m=None):
    """Distinct observed nights with a usable epoch in [lo, hi] (diagnostic: how many nights could show an event)."""
    t = np.asarray(t, float)
    if m is not None:
        t = t[np.isfinite(np.asarray(m, float))]
    t = t[np.isfinite(t)]
    return int(len(np.unique(np.floor(t[(t >= lo) & (t <= hi)]))))


def inject(t, m, rng, kind):
    t = np.asarray(t, float); m = np.asarray(m, float)
    t0 = float(rng.uniform(t.min(), t.max()))
    if kind == "dip":
        A = float(rng.uniform(0.1, 1.0)); w = float(np.exp(rng.uniform(np.log(1.0), np.log(30.0))))
        fl = 1.0 - (1.0 - 10 ** (-0.4 * A)) * np.exp(-0.5 * ((t - t0) / (w / 2.355)) ** 2)
        return m - 2.5 * np.log10(fl), dict(kind=kind, amp=A, width=w, nights_in=nights_covered(t, t0 - w / 2, t0 + w / 2, m))
    if kind == "outburst":
        A = float(rng.uniform(0.2, 2.0)); tau = float(np.exp(rng.uniform(np.log(2.0), np.log(20.0))))
        x = np.where(t >= t0, np.exp(-(t - t0) / tau), np.exp((t - t0) / 0.5))
        return (m - 2.5 * np.log10(1.0 + (10 ** (0.4 * A) - 1.0) * x),
                dict(kind=kind, amp=A, width=tau, nights_in=nights_covered(t, t0, t0 + tau, m)))
    if kind == "trend":
        A = float(rng.uniform(0.1, 1.0)) * (1 if rng.random() < 0.5 else -1)
        return m + A * (t - t.min()) / max(np.ptp(t), 1.0), dict(kind=kind, amp=abs(A), width=float(np.ptp(t)),
                                                                  nights_in=nights_covered(t, t.min(), t.max()))
    if kind == "drw":
        sig = float(rng.uniform(0.05, 0.3)); tau = float(np.exp(rng.uniform(np.log(10.0), np.log(100.0))))
        x = np.zeros(len(t)); x[0] = rng.normal(0, sig)
        for i in range(1, len(t)):
            a = np.exp(-(t[i] - t[i - 1]) / tau)
            x[i] = a * x[i - 1] + rng.normal(0, sig * np.sqrt(1 - a * a))
        return m + x, dict(kind=kind, amp=sig, width=tau, nights_in=nights_covered(t, t.min(), t.max()))
    raise ValueError(kind)


KINDS = ["dip", "outburst", "trend", "drw"]
# gate cells, fixed 12 Dec 2026 before any pilot data: (kind, minimum amplitude, minimum width) -> recovery >= 0.5
GATE_CELLS = [("dip", 0.3, 3.0), ("outburst", 0.5, 0.0), ("trend", 0.3, 0.0), ("drw", 0.15, 0.0)]
