"""Cyclotron hump detection. This file is hashed into frozen.json: any edit after
calibration makes search.py refuse to run.

Null model: WD blackbody + dust blackbody + one or two companion templates, each
companion with a small smooth multiplicative freedom (held by a prior).
Test model: null + gaussians in ln(lambda) at 107.1/(n B) um, amplitudes >= 0,
limited to WINDOW consecutive harmonics (a comb that may skip freely fits anything).
S = (chi2_null - chi2_test) / max(1, reduced chi2 of the test model).
"""
import numpy as np
from scipy.optimize import nnls

LMIN, LMAX = 0.75, 5.0
NBINS = (35, 102)
EDGES = {n: np.geomspace(LMIN, LMAX, n + 1) for n in NBINS}
TWD = (4000, 5000, 6000, 7000, 8000, 10000, 13000, 18000, 30000)
TDUST = (0, 300, 450, 600, 800, 1000, 1300, 1800)
BGRID = np.geomspace(5, 150, 200)
WIDTHS = (0.05, 0.08, 0.12, 0.15)
TOPK = 25
HALF_MIN = 9.0                  # S each date half must reach at the full-data field
WINDOW = 3                    # consecutive harmonics allowed to emit
MIDDLE = 0.3                  # middle harmonic >= MIDDLE * (sum of its two neighbours)
SMOOTH = (0.15, 0.10)          # prior sigma of the linear and quadratic template terms
MIN_BINS = {35: 12, 102: 30}


def one_bin(R, a, b):
    m = (R[:, 1] >= a) & (R[:, 1] < b) & np.isfinite(R[:, 3]) & (R[:, 4] > 0)
    if not m.any():
        return None
    x, e = R[m, 3], R[m, 4]
    if m.sum() >= 3:
        md = np.median(x)
        s = max(1.4826 * np.median(abs(x - md)), np.median(e))
        k = abs(x - md) < 4 * s
        x, e = x[k], e[k]
    w = e ** -2.
    mu = (x * w).sum() / w.sum()
    er = w.sum() ** -.5
    if len(x) > 1:
        er *= max(1, np.sqrt(((x - mu) ** 2 * w).sum() / (len(x) - 1)))
    return mu, er


def binned(R, nb):
    """Array (nb, 2) of flux and formal error; NaN where a bin is empty."""
    out = np.full((nb, 2), np.nan)
    for i, (a, b) in enumerate(zip(EDGES[nb][:-1], EDGES[nb][1:])):
        r = one_bin(R, a, b)
        if r:
            out[i] = r
    return out


def centres(nb):
    return np.sqrt(EDGES[nb][1:] * EDGES[nb][:-1])


def spectrum(rows, nb):
    """(l, y, e, blanks) for the target; blanks has one binned flux row per blank spot.

    Error per bin = max(formal, robust blank-spot scatter, 2 percent of flux)."""
    tg = binned(rows[rows[:, 0] == 0], nb)
    ids = np.unique(rows[rows[:, 0] > 0, 0])
    bl = np.array([binned(rows[rows[:, 0] == i], nb)[:, 0] for i in ids]) if len(ids) else \
        np.empty((0, nb))
    e = tg[:, 1].copy()
    for j in range(nb):
        v = bl[:, j][np.isfinite(bl[:, j])]
        if len(v) >= 3:
            sc = max(1.4826 * np.median(abs(v - np.median(v))), abs(np.median(v)))
            e[j] = max(e[j], sc)
    e = np.maximum(e, 0.02 * np.abs(tg[:, 0]))
    k = np.isfinite(tg[:, 0]) & np.isfinite(e) & (e > 0)
    return centres(nb)[k], tg[k, 0], e[k], bl[:, k]


def bb(l, T):
    return l ** -3 / np.expm1(np.minimum(14388 / (l * T), 600))


def norm(x):
    return x / max(np.abs(x).max(), 1e-300)


_R = np.load(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "wdratio.npy"))[0]
_RS = np.convolve(np.r_[_R[:2][::-1], _R, _R[-2:][::-1]], np.ones(5) / 5, "valid")


def wd_cols(l, T):
    """White dwarf continuum: smooth glow, and the same times the measured shape of
    ordinary round-one white dwarfs. Non-negative weights interpolate between the two."""
    b = norm(bb(l, T))
    return [b, b * np.interp(np.log(l), np.log(centres(102)), _RS)]


class Library:
    """Companion templates on the 102-bin grid, interpolated onto any wavelengths."""

    def __init__(self, names, spt, l, flux):
        self.names, self.spt, self.l, self.flux = list(names), list(spt), l, flux

    @classmethod
    def load(cls, path):
        z = np.load(path)
        return cls(z["names"], z["spt"], z["l"], z["flux"])

    def at(self, l):
        out = np.array([np.interp(np.log(l), np.log(self.l), f) for f in self.flux]).T
        ref = (l > 1.0) & (l < 2.4)
        return out / np.maximum(out[ref].mean(0), 1e-30) if ref.any() else out


def coarse(l, y, e, lib):
    """Best TOPK (chi2, T_wd, T_dust, companions, companion amplitudes) without freedom."""
    T = lib.at(l) / e[:, None]
    yw = y / e
    n = T.shape[1]
    comps = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
    res = []
    for tw in TWD:
        w = [c / e for c in wd_cols(l, tw)]
        for td in TDUST:
            base = w + ([norm(bb(l, td)) / e] if td else [])
            B = np.array(base).T
            for c in comps:
                A = np.column_stack([B] + [T[:, i] for i in c]) if c else B
                co, r = nnls(A, yw, maxiter=200)
                res.append((r * r, tw, td, c, co[len(base):]))
    res.sort(key=lambda z: z[0])
    return res[:TOPK]


def design(l, e, lib_at, combo):
    """Weighted design matrix, penalty rows appended, and column bookkeeping."""
    _, tw, td, comp, amp = combo
    x = np.log(l / 1.8)
    cols = wd_cols(l, tw) + ([norm(bb(l, td))] if td else [])
    nbase = len(cols)
    pen = []
    for i, c0 in zip(comp, amp):
        t = lib_at[:, i]
        cols.append(t)
        for power, sig in ((1, SMOOTH[0]), (2, SMOOTH[1])):
            for sign in (1, -1):
                pen.append((len(cols), 1.0 / (sig * max(c0, 1e-3 * np.median(e)))))
                cols.append(sign * t * x ** power)
    A = np.array(cols).T / e[:, None]
    P = np.zeros((len(pen), A.shape[1]))
    for r, (j, v) in enumerate(pen):
        P[r, j] = v
    return np.vstack([A, P]), nbase


def humps(l, B, wd):
    """Columns for the harmonics of B whose centres lie inside the band.

    Only harmonics that stay resolved at this width are used (spacing to the next
    one >= 1.5 widths); otherwise a dense comb imitates any continuum."""
    n = np.arange(1, 9)
    n = n[np.log((n + 1) / n) >= 1.5 * wd]
    lam = 107.1 / (n * B)
    lam = lam[(lam >= LMIN) & (lam <= LMAX)]
    return np.exp(-.5 * (np.log(l[:, None] / lam[None, :]) / wd) ** 2), lam


def windows(l, B, wd):
    """(columns, wavelengths) for every run of WINDOW consecutive harmonics of B."""
    H, lam = humps(l, B, wd)
    if len(lam) < 2:
        return []
    out = []
    for a in range(max(1, len(lam) - WINDOW + 1)):
        W = H[:, a:a + WINDOW].copy()
        if W.shape[1] == 3:          # no gap inside a run: an empty middle one is penalised
            W[:, 0] += MIDDLE * W[:, 1]
            W[:, 2] += MIDDLE * W[:, 1]
        out.append((W, lam[a:a + WINDOW]))
    return out


def analyse(l, y, e, lib, combos=None, full=True, bgrid=None):
    """Fit null and test models to one binned spectrum."""
    bgrid = BGRID if bgrid is None else np.asarray(bgrid, float)
    if combos is None:
        combos = coarse(l, y, e, lib)
    at = lib.at(l)
    designs = [design(l, e, at, c) for c in combos]
    zeros = [np.zeros(A.shape[0] - len(l)) for A, _ in designs]
    Y = [np.r_[y / e, z] for z in zeros]
    null = [nnls(A, b, maxiter=500) for (A, _), b in zip(designs, Y)]
    i0 = int(np.argmin([r for _, r in null]))
    chi_null = null[i0][1] ** 2
    best = (np.inf,) + (None,) * 6
    prof = np.full(len(bgrid), np.inf)
    for wd in WIDTHS:
        for ib, B in enumerate(bgrid):
            for H, lam in windows(l, B, wd):
                Hw = H / e[:, None]
                for k, (A, _) in enumerate(designs):
                    M = np.zeros((A.shape[0], A.shape[1] + len(lam)))
                    M[:, :A.shape[1]] = A
                    M[:len(l), A.shape[1]:] = Hw
                    co, r = nnls(M, Y[k], maxiter=500)
                    if r * r < prof[ib]:
                        prof[ib] = r * r
                    if r * r < best[0]:
                        best = (r * r, B, wd, k, co, H, lam)
    chi_test, B, wd, k, co, H, lam = best
    A, nbase = designs[k]
    npar = (co > 0).sum()
    scale = max(1.0, chi_test / max(1, len(l) - npar))
    S = max(0.0, chi_null - chi_test) / scale
    out = dict(S=float(S), B=float(B), width=float(wd), n=int(len(l)),
               chi2_null=float(chi_null / max(1, len(l) - (null[i0][0] > 0).sum())))
    if not full:
        return out
    h = co[A.shape[1]:]
    M = np.zeros((A.shape[0], A.shape[1] + len(lam)))
    M[:, :A.shape[1]] = A
    M[:len(l), A.shape[1]:] = H / e[:, None]
    carry = 0
    for j in range(len(lam)):
        if h[j] > 0:
            r = nnls(np.delete(M, A.shape[1] + j, 1), Y[k], maxiter=500)[1]
            carry += (r * r - chi_test) / scale > 4
    ok = prof <= chi_test + 9 * scale
    cont = (A[:len(l)] @ co[:A.shape[1]]) * e
    model = H @ h
    ip = int(np.argmax(model))
    out.update(n_harm=int(carry), single=bool(carry < 2),
               dB=float((bgrid[ok].max() - bgrid[ok].min()) / 2),
               peak_ratio=float(model[ip] / max(cont[ip], 1e-9)),
               peak_uJy=float(model[ip]), peak_um=float(l[ip]))
    # best null solution: what the companion and dust are
    _, tw, td, comp, amp = combos[i0]
    A0, nb0 = designs[i0]
    co0 = null[i0][0]
    lin = (A0[:len(l)] * e[:, None]) * co0[None, :]
    band = (l > 1.0) & (l < 2.5)
    frac = float(lin[band, nb0:].sum() / max(lin[band].sum(), 1e-9)) if comp else 0.0
    drop = 0.0
    if comp:
        base = lin[:, :nb0].shape[1]
        r = nnls(A0[:len(l), :base], y / e, maxiter=500)[1]
        drop = r * r - chi_null
    out.update(companion="+".join(lib.names[i] for i in comp) or "none",
               companion_spt=[float(lib.spt[i]) for i in comp], companion_frac=frac,
               red=bool(frac > 0.2 and drop > 25), T_wd=int(tw), T_dust=int(td),
               _model=(A0[:len(l)] @ co0) * e)
    return out


def flicker(rows, l, model):
    """Excess scatter of single exposures about the best smooth model.

    Blank-spot scatter in the same 35 wavelength ranges sets the noise, so crowding and
    detector trouble do not count. Returns (significance per exposure, fractional rms)."""
    t = rows[(rows[:, 0] == 0) & np.isfinite(rows[:, 3]) & (rows[:, 4] > 0)
             & (rows[:, 1] >= LMIN) & (rows[:, 1] < LMAX)]
    b = rows[(rows[:, 0] > 0) & np.isfinite(rows[:, 3]) & (rows[:, 4] > 0)]
    m = np.interp(np.log(t[:, 1]), np.log(l), model)
    s = t[:, 4].copy()
    for a, z in zip(EDGES[35][:-1], EDGES[35][1:]):
        i = (t[:, 1] >= a) & (t[:, 1] < z)
        v = b[(b[:, 1] >= a) & (b[:, 1] < z), 3]
        if len(v) >= 8:
            s[i] = np.maximum(s[i], 1.4826 * np.median(abs(v - np.median(v))))
    s = np.hypot(s, 0.03 * abs(m))
    z = (t[:, 3] - m) / s
    z2 = np.minimum(z * z, 25.0)            # one wild exposure cannot carry the star
    good = m > 2 * s                        # only where one exposure can see the star
    frac = float(np.sqrt(max(0, np.median((t[good, 3] / m[good] - 1) ** 2) / .4549
                 - np.median((s[good] / m[good]) ** 2)))) if good.sum() > 20 else 0.0
    return float(z2.mean()), frac


def analyse_star(rows, lib, extras=True):
    """Statistics for one star: both binnings, date halves, blank spots."""
    res = {"bins": {}}
    top = {}
    for nb in NBINS:
        l, y, e, bl = spectrum(rows, nb)
        if len(l) < MIN_BINS[nb]:
            return dict(ok=False, reason=f"only {len(l)} of {nb} bins filled")
        top[nb] = coarse(l, y, e, lib)
        res["bins"][nb] = analyse(l, y, e, lib, top[nb])
    main = res["bins"][102]
    res.update(ok=True, S=min(res["bins"][n]["S"] for n in NBINS))
    for k in ("B", "dB", "width", "n_harm", "single", "peak_ratio", "peak_uJy", "peak_um",
              "chi2_null", "companion", "companion_spt", "companion_frac", "red", "T_wd",
              "T_dust"):
        res[k] = main[k]
    l, y, e, bl = spectrum(rows, 102)
    res["sn"] = float(np.median(y / e))
    mod = main.pop("_model")
    res["bins"][35].pop("_model", None)
    res["V"], res["vfrac"] = flicker(rows, l, mod)
    res["V_half"] = [flicker(rows[q], l, mod)[0] for q in
                     (rows[:, 5] < np.median(rows[:, 5]), rows[:, 5] >= np.median(rows[:, 5]))]
    # halves by date (35 bins: each half has about half the exposures)
    mid = np.median(rows[rows[:, 0] == 0, 5])
    halves = []
    for sel in (rows[:, 5] < mid, rows[:, 5] >= mid):
        lh, yh, eh, _ = spectrum(rows[sel], 35)
        if len(lh) < MIN_BINS[35]:
            halves.append(dict(S=0.0, B=0.0, n=len(lh)))
            continue
        h = analyse(lh, yh, eh, lib, top[35], full=False)
        # used by the rule: this half at the full-data field
        h["S_at_B"] = analyse(lh, yh, eh, lib, top[35], full=False, bgrid=[main["B"]])["S"]
        halves.append(h)
    res["halves"] = [{k: h.get(k, 0.0) for k in ("S", "B", "n", "S_at_B")} for h in halves]
    a, b = halves
    # each half must support the full-data field on its own. Free fits of a half can
    # land on a harmonic alias of the same field, so the halves are tested at main B.
    res["half_agree"] = bool(min(a.get("S_at_B", 0.0), b.get("S_at_B", 0.0)) > HALF_MIN)
    if extras:
        l, y, e, bl = spectrum(rows, 35)
        res["blank_S"] = []
        for v in bl:
            k = np.isfinite(v)
            if k.sum() >= MIN_BINS[35]:
                res["blank_S"].append(analyse(l[k], v[k], e[k], lib,
                                              [c for c in top[35][:8]], full=False)["S"])
    return res


def detected(res, thresholds):
    """The frozen detection rule."""
    if not res.get("ok"):
        return False
    return bool(res["S"] > thresholds["red" if res["red"] else "nored"] and res["half_agree"])
