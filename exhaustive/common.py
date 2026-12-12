"""Shared pieces of the exhaustive search (EXHAUSTIVE.md): pilot tiles, DR4 target states, ZTF light curves,
injection helpers, frozen-file hashing. Data access reuses realsky.py unchanged (ZTF DR23 HATS on S3, Gaia DR4 TAP).

DR4 states (EXHAUSTIVE.md):
  U0  no gaiadr4.vari_summary row, flag empty          (never assessed by DR4)
  U1  vari_summary row, flag NON_VARIABLE or empty     (assessed, not flagged)
  U2  flag POSSIBLE
  KNOWN  flag VARIABLE                                 (positives for known-variable recovery, never targets)
"""
import hashlib, json, os, sys
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from lunar_alias import lunar_class, lunar_verdict, lunar_reject   # deviations 1-2 (EXHAUSTIVE.md log)
os.environ.setdefault("GAIA_RELEASE", "dr4")

PILOT_SEED = 20261212
NOT_STELLAR = {"AGN", "GALAXY", "QSO", "MICROLENSING"}
ERR_FLOOR = 0.005          # mag, added in quadrature to ZTF errors in every statistic
LUNAR = 29.530589
YEAR = 365.25


def u_state(vari_id, flag):
    """DR4 variability state of one star: U0, U1, U2 or KNOWN."""
    flag = "" if flag is None or (isinstance(flag, float) and np.isnan(flag)) else str(flag).strip().upper()
    if flag == "VARIABLE":
        return "KNOWN"
    if flag == "POSSIBLE":
        return "U2"
    no_row = vari_id is None or (isinstance(vari_id, float) and np.isnan(vari_id)) or pd.isna(vari_id)
    if no_row and flag == "":
        return "U0"
    return "U1"


def pilot_tiles(manifest, n_dev=2, n_sealed=2, seed=PILOT_SEED, dec_min=-25.0):
    """Seeded choice of pilot tiles from channel 1's search tiles: dev tiles set thresholds, sealed tiles measure the gate.
    Moderate-density tiles only, so a pilot finishes inside one 6 h job."""
    pool = [t for t in manifest["search"] if 1e5 <= t.get("rows", 0) <= 4e5 and t["dec"] >= dec_min]
    pool = sorted(pool, key=lambda t: t["id"])
    rng = np.random.default_rng(seed)
    pick = [pool[i] for i in rng.choice(len(pool), n_dev + n_sealed, replace=False)]
    return pick[:n_dev], pick[n_dev:]


def load_tile(tile, cache, scratch):
    """Isolated DR4 stars (G 13-18.5, no other Gaia star within 3 arcsec) with their ZTF r light curve.
    Returns a DataFrame with Gaia columns, u_state and arrays t, m, e."""
    from realsky import gaia_tile, ztf_tile, crossmatch
    z = ztf_tile(tile, scratch)
    g = gaia_tile(tile, cache)
    m = crossmatch(z, g, field=g)
    zz = z.reset_index(drop=True)
    out = m.reset_index(drop=True).copy()
    out["u_state"] = [u_state(v, f) for v, f in zip(out.vari_id.values, out.phot_variable_flag.values)]
    out["t"] = [zz.t.iat[i] for i in out.zi.values]
    out["m"] = [zz.m.iat[i] for i in out.zi.values]
    out["e"] = [zz.e.iat[i] for i in out.zi.values]
    out["tile"] = tile["id"]
    return out


def targets(df):
    """DR4-unflagged stars searched by every channel (same RUWE rule as channel 1)."""
    return df[df.u_state.isin(["U0", "U1", "U2"]) & (df.ruwe < 1.4)]


def constants(df):
    """Matched-constant reference: stars DR4 assessed and called NON_VARIABLE, RUWE < 1.4.
    Some are unrecognised variables, so every false-alarm rate measured on them is an upper bound."""
    return df[(df.u_state == "U1") & (df.phot_variable_flag.astype(str).str.upper() == "NON_VARIABLE") & (df.ruwe < 1.4)]


def known(df, classes=None):
    k = df[(df.u_state == "KNOWN") & ~df.best_class_name.astype(str).str.upper().isin(NOT_STELLAR)]
    if classes is not None:                      # exact class names, as realsky.ZTF_VISIBLE
        k = k[k.best_class_name.astype(str).str.upper().isin({c.upper() for c in classes})]
    return k


def clean(t, m, e):
    t = np.asarray(t, float); m = np.asarray(m, float); e = np.asarray(e, float)
    ok = np.isfinite(t) & np.isfinite(m) & np.isfinite(e) & (e > 0)
    o = np.argsort(t[ok])
    return t[ok][o], m[ok][o], np.sqrt(e[ok][o] ** 2 + ERR_FLOOR ** 2)


def is_alias(period, tol=0.005):
    """Hard sampling aliases of ZTF: 1 d and its harmonics, the year with its halves/doubles, and (deviation 2) the
    three hard lunar windows 1.0351 d, 0.9673 d, 29.53 d.  Lunar harmonics are not hard: see lunar_alias.lunar_verdict."""
    base = [1.0, 0.5, 1 / 3, 2.0, 1 / (1 - 1 / YEAR), 1 / (1 + 1 / YEAR), YEAR, YEAR / 2]
    base += [b / 2 for b in base[4:6]] + [2 * b for b in base[4:6]]
    return any(abs(period - b) / b < tol for b in base) or lunar_class(period) == "HARD"


def file_sha(paths):
    h = hashlib.sha256()
    for p in sorted(paths):
        h.update(open(p, "rb").read())
    return h.hexdigest()[:16]


def json_sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=float).encode()).hexdigest()[:16]


def binned_rate(df, flag, by, edges):
    """Recovery fraction of boolean column `flag` in bins of column `by`."""
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = df[(df[by] >= lo) & (df[by] < hi)]
        out.append(dict(lo=float(lo), hi=float(hi), n=int(len(s)), rate=float(s[flag].mean()) if len(s) else None))
    return out
