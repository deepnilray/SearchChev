import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import model as md
import samples as sm
import fetch as fe
from dasch_api import LC_COLS


def synth_field(n=15, P=400, seed=0, trend_star=None, A=0.0):
    rng = np.random.default_rng(seed)
    L = rng.uniform(11, 12.5, n); col = rng.uniform(0.5, 1.0, n)
    t = np.sort(rng.uniform(1890, 1990, P))
    zp = rng.normal(0, 0.3, P); bm = rng.normal(0, 0.08, P); bc = rng.normal(0, 0.15, P)
    stars = []
    for k in range(n):
        keep = rng.random(P) < 0.8
        m = L[k] + zp + bm * (L[k] - 11.7) + bc * (col[k] - 0.75) + rng.normal(0, 0.1, P)
        if k == trend_star: m = m + A * (t - 1940) / 100
        stars.append(dict(plate_id=np.where(keep)[0], m=m[keep], col=col[k], mag=L[k] + 0.6 * col[k], t=t[keep]))
    return stars


def test_differential_removes_plate_terms():
    st = synth_field()
    out = md.differential(st)
    for s, c in zip(st, out):
        ok = np.isfinite(c)
        assert ok.mean() > 0.95
        assert np.std(c[ok] - np.median(c[ok])) < 0.16          # 0.1 point noise; 0.3+ mag plate terms removed


def test_differential_keeps_trend_and_is_additive():
    base = synth_field(seed=3)
    inj = synth_field(seed=3, trend_star=0, A=0.5)
    c0 = md.differential(base)[0]; c1 = md.differential(inj)[0]
    sig = inj[0]["m"] - base[0]["m"]
    ok = np.isfinite(c0) & np.isfinite(c1)
    assert np.allclose(c1[ok] - c0[ok], sig[ok], atol=1e-9)    # leave-one-out: the star's own signal passes unchanged


def test_huber_mean_and_D():
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(1890, 1990, 800)); r = rng.normal(0, 0.12, 800); sig = np.full(800, 0.12)
    mu, se, n, ncl = md.huber_mean(r, sig, md.clusters(t))
    assert abs(mu) < 4 * se and 0.002 < se < 0.02
    s0 = md.star_stats(t, r, sig)
    s1 = md.star_stats(t, r + 0.4 * (t >= md.GAP_HI), sig)
    assert abs(s0["D"]) < 5 * s0["sD"]
    assert abs(s1["D"] - 0.4) < 0.08 and s1["D"] / s1["sD"] > 5


def test_episode_found():
    rng = np.random.default_rng(2)
    t = np.sort(rng.uniform(1890, 1990, 1000)); r = rng.normal(0, 0.1, 1000); sig = np.full(1000, 0.1)
    r = r + 0.6 * ((t > 1920) & (t < 1930))
    E, z, tc, w = md.episode(t, r, sig, md.clusters(t))
    assert abs(E - 0.6) < 0.15 and z > 5 and 1918 < tc < 1932


def test_naive_wls():
    t = np.linspace(1890, 1990, 200); m = 12 + 0.15 * (t - 1940) / 100
    S, tS = md.naive_wls(t, m + np.random.default_rng(0).normal(0, 0.05, 200), np.full(200, 0.1))
    assert abs(S - 0.15) < 0.03 and tS > 5


def test_inject_shapes():
    rng = np.random.default_rng(0); t = np.linspace(1890, 1990, 100)
    assert np.isclose(np.ptp(md.inject(t, "linear", 0.2, rng)), 0.2)
    s = md.inject(t, "step", 0.3, rng); assert set(np.round(np.unique(s), 6)) <= {0.0, 0.3}
    e = md.inject(t, "episode", 0.5, rng); assert e.max() == 0.5 and e.min() == 0.0


def test_corrections_remove_series_epoch_offset():
    rng = np.random.default_rng(0); n = 20000
    P = pd.DataFrame(dict(ser=rng.integers(0, 3, n).astype(np.int16), t=rng.uniform(1890, 1990, n), r=rng.normal(0, 0.1, n),
                          col=rng.uniform(0.4, 1.4, n), L=rng.uniform(10, 13, n), cdist=rng.uniform(0, 20, n), lim=np.full(n, 15.0)))
    P["block"] = md.block_of(P.t.values)
    P.loc[(P.ser == 1) & (P.block == 2), "r"] += 0.2            # a series x epoch offset after the gap
    P = md.bins_for(P)
    tab = md.fit_corrections(P)
    corr = md.apply_corrections(P, tab)
    sel = (P.ser == 1) & (P.block == 2)
    assert abs(np.median((P.r - corr)[sel])) < 0.03


def test_f3_class():
    assert sm.f3_class_ok("F3V") and sm.f3_class_ok("F3IV") and sm.f3_class_ok("F3") and sm.f3_class_ok("F3 IV/V")
    assert not sm.f3_class_ok("F3III") and not sm.f3_class_ok("F2V") and not sm.f3_class_ok("F3Ib")
    assert sm.tyc_norm("6727 00524 1") == "TYC6727-524-1"


def test_shards_balance():
    T = pd.DataFrame(dict(name=[f"s{i}" for i in range(300)], sample=["kepler_lund"] * 100 + ["tycho_f3"] * 200,
                          ra=np.arange(300.0), dec=0.0, mag=11.0))
    S = sm.assign_shards(T, 2)
    assert (S[S["sample"] == "kepler_lund"].shard == 0).all() and set(S.shard) == {0, 1}


def test_minimal_clean():
    n = 50; rng = np.random.default_rng(0)
    d = {c: np.zeros(n) for c in LC_COLS}
    d["date_jd"] = np.sort(rng.uniform(2411000, 2447500, n)); d["series"] = np.array(["a"] * n, dtype="U8")
    d["plate_number"] = np.arange(n, dtype=float); d["limiting_mag_local"] = np.full(n, 16.0)
    d["magcal_magdep"] = 12 + rng.normal(0, 0.1, n); d["magcal_magdep_rms"] = np.full(n, 0.1)
    d["gsc_bin_index"] = np.full(n, 5.0); d["sextractor_number"] = np.full(n, 1.0)
    d["magcal_magdep_rms"][:5] = 0.5; d["magcal_magdep"][5:10] = 15.9
    cl = fe.minimal_clean(d)
    assert len(cl["t"]) == 40 and cl["frozen"].all() and np.all(np.diff(cl["t"]) >= 0)


def test_calib05_break_and_gap_alignment():
    import calib05 as C
    rng = np.random.default_rng(3)
    t = np.sort(np.concatenate([rng.uniform(1890, 1953, 300), rng.uniform(1969.5, 1990, 120)]))
    sig = np.full(len(t), 0.1)
    r0 = rng.normal(0, 0.1, len(t))
    y, better, u = C.best_break(t, r0 + 0.5 * (t >= 1930), sig)          # a step inside the early era
    assert better and abs(y - 1930) <= 2 and np.isfinite(u).all()
    f = C.feats(t, r0 + 0.5 * (t >= 1930), sig)
    assert not f["gap_aligned"] and f["stab"] < 1.5 and 0.2 < f["D"] < 0.5          # D dilutes a step inside the early era
    g = C.feats(t, r0 + 0.5 * (t >= 1960), sig)                            # a jump across the Menzel gap
    assert g["gap_aligned"]
    h = C.feats(t, r0 + 0.5 * (t - 1940) / 100, sig)                       # a linear fade is not a gap break
    assert not h["gap_aligned"] and abs(h["S"] - 0.5) < 0.15


def test_calib05_rule_needs_all_three():
    import calib05 as C
    z = np.array([6.0, 6.0, 6.0, 6.0, 3.0]); d = np.array([0.4, 0.1, 0.4, 0.4, 0.4])
    stab = np.array([1.0, 1.0, 3.0, 1.0, 1.0]); ga = np.array([False, False, False, True, False])
    out = C.rule(z, np.zeros(5), d, np.zeros(5), stab, np.full(5, 1.5), ga, 5.0, 0.25)
    assert out.tolist() == [True, False, False, False, False]


def test_testfields_pick_keeps_separation():
    import pandas as pd
    import testfields as T
    rng = np.random.default_rng(1)
    cand = pd.DataFrame(dict(ra=rng.uniform(0, 360, 3000), dec=np.degrees(np.arcsin(rng.uniform(-1, 1, 3000)))))
    p1 = pd.DataFrame(dict(ra=[10.0, 200.0], dec=[0.0, 40.0]))
    k = T.pick(cand, p1, n=200)
    assert len(k) == 200
    assert T.sep(k.ra.values[:, None], k.dec.values[:, None], p1.ra.values[None], p1.dec.values[None]).min() > T.SEP_P1
    d = T.sep(k.ra.values[:, None], k.dec.values[:, None], k.ra.values[None], k.dec.values[None])
    assert d[~np.eye(len(k), dtype=bool)].min() > T.SEP_OWN
