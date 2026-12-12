import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import u_state, is_alias, pilot_tiles, clean, ROOT
import ch07_bls as c7
import ch08_aperiodic as c8


def ztf_like(n=600, seed=0, span=1800.0, sig=0.02):
    rng = np.random.default_rng(seed)
    nights = np.sort(rng.choice(int(span), n // 2, replace=False)).astype(float)
    t = np.sort(np.concatenate([nights + 0.2, nights + 0.23]) + rng.uniform(0, 0.01, n))
    e = np.full(n, sig)
    return t, 16.0 + rng.normal(0, sig, n), e


def test_u_state():
    assert u_state(np.nan, "") == "U0"
    assert u_state(None, "") == "U0"
    assert u_state(123, "NON_VARIABLE") == "U1"
    assert u_state(123, "") == "U1"
    assert u_state(np.nan, "POSSIBLE") == "U2"
    assert u_state(123, "VARIABLE") == "KNOWN"


def test_alias():
    assert is_alias(1.0) and is_alias(0.5) and is_alias(1.0350) and is_alias(29.53) and is_alias(365.25)
    assert not is_alias(3.7) and not is_alias(0.37) and not is_alias(12.3)


def test_pilot_tiles_deterministic_and_disjoint():
    man = dict(search=[dict(id=i, rows=200000, dec=10.0) for i in range(50)] + [dict(id=99, rows=10, dec=0.0)])
    a, b = pilot_tiles(man); c, d = pilot_tiles(man)
    ids = [t["id"] for t in a + b]
    assert ids == [t["id"] for t in c + d] and len(set(ids)) == 4 and 99 not in ids


def test_eclipse_found_and_noise_rejected():
    t, m, e = ztf_like()
    rng = np.random.default_rng(1)
    P, dur, D = 4.37, 0.15, 0.3
    ph = ((t - 1.1 + 0.5 * P) % P) - 0.5 * P
    m_ecl = m + np.where(np.abs(ph) < dur / 2, D, 0.0)
    assert c7.prefilter(t, m_ecl, e)
    assert not c7.prefilter(t, m, e)
    r = c7.bls(t, m_ecl, e)
    assert c7.period_match(r["period"], P) and c7.passes(r, 7.0)


def test_grid_step():
    f = c7.frequency_grid(1800.0)
    assert f[0] == 1 / c7.PMAX and abs(f[-1] - 1 / c7.PMIN) < 1e-9
    assert np.max(np.diff(f)) * 1800.0 <= c7.DURATIONS.min() / c7.PHASE_TOL * f[-1] * 1.001


def test_inject7_shape():
    t, m, e = ztf_like()
    m2, p = c7.inject(t, m, np.random.default_rng(3))
    assert m2.shape == m.shape and np.all(m2 >= m) and p["inj_duration"] <= 0.15 * p["inj_period"] + 1e-12


def test_stats_and_score():
    rows = []
    for s in range(300):
        t, m, e = ztf_like(seed=s)
        rows.append(c8.stats(t, m, e))
    ref = pd.DataFrame(rows)
    table = c8.reference_table(ref)
    sc = [c8.score(r, table) for r in rows]
    thr = c8.threshold(sc, 0.01)
    t, m, e = ztf_like(seed=999)
    m2, p = c8.inject(t, m, np.random.default_rng(0), "dip")
    m2 = m + 0.6 * np.exp(-0.5 * ((t - t.mean()) / 10.0) ** 2)      # strong 10-d dip
    assert c8.score(c8.stats(t, m2, e), table) > thr
    m3 = m + 0.5 * (t - t.min()) / np.ptp(t)                         # slow trend
    assert c8.score(c8.stats(t, m3, e), table) > thr


def test_stetson_needs_pairs():
    t = np.arange(100) * 3.0; m = np.full(100, 15.0) + np.random.default_rng(0).normal(0, 0.01, 100); e = np.full(100, 0.01)
    assert np.isnan(c8.stats(t, m, e)["stetson_j"])


def test_injections_all_kinds():
    t, m, e = ztf_like()
    for k in c8.KINDS:
        m2, p = c8.inject(t, m, np.random.default_rng(5), k)
        assert np.all(np.isfinite(m2)) and p["kind"] == k


def test_clean_sorts_and_floors():
    t, m, e = clean([3, 1, 2, np.nan], [1, 2, 3, 4], [0.001, 0.001, 0.001, 0.001])
    assert list(t) == [1, 2, 3] and np.all(e > 0.005)


def test_lunar_alias_cut_same_everywhere():
    """Deviation 2026-12-12: one lunar-alias list in lunar_alias.py, dr4bulk.py and xray/common.py."""
    import importlib.util, lunar_alias as L
    def load(name, path):
        spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, path)); m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m); return m
    d4 = load("dr4bulk_mod", "dr4bulk/dr4bulk.py")
    sys.path.insert(0, os.path.join(ROOT, "xray")); xc = load("xray_common", "xray/common.py")
    assert np.allclose(L.ALIASES, d4.LUNAR_ALIASES) and np.allclose(L.ALIASES, xc.LUNAR_ALIASES)
    for p in (1.0350, 1.0351, 0.5175, 0.3450, 2.0701, 3.1052, 29.53, 14.765, 9.8435, 59.06, 88.59, 1.0351 * 1.004):
        assert L.lunar_alias(p) and is_alias(p) and d4.alias_flag(1 / p) != "" and xc.is_alias(1 / p), p
    for p in (3.7, 0.37, 12.3, 1.0351 * 1.006, 45.0, float("nan"), -1.0035):
        assert not L.lunar_alias(p), p
    assert d4.alias_flag(1 / 1.0351) == "lunar" and d4.alias_flag(1.0) == "1d"
