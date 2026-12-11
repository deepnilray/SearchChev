import os, sys, re
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import analysis as an
import catalogs as cat
import run_shard as rs
from dasch_api import parse_lc, LC_COLS


def fake_lc(n=300, seed=0, **over):
    rng = np.random.default_rng(seed)
    jd = np.sort(rng.uniform(2411000, 2447500, n))
    d = {c: np.zeros(n) for c in LC_COLS}
    d["date_jd"] = jd; d["series"] = np.array(rng.choice(["a", "i", "mc"], n), dtype="U8")
    d["plate_number"] = np.arange(n, dtype=float); d["limiting_mag_local"] = np.full(n, 16.0)
    d["magcal_magdep"] = 12 + rng.normal(0, 0.1, n); d["magcal_magdep_rms"] = np.full(n, 0.1)
    d["gsc_bin_index"] = np.full(n, 5.0); d["sextractor_number"] = np.full(n, 1.0)
    d.update(over); return d


def test_series_filter_and_flags():
    lc = fake_lc(100)
    lc["series"][:10] = "ai"          # meteor
    lc["aflags"][10:20] = 1 << 6      # high background
    lc["bflags"][20:30] = 1 << 1      # blended
    lc["reject_flag"][30:40] = 1
    lc["magcal_magdep"][40:50] = 15.8  # within 0.5 of limiting
    lc["ellipticity"][50:55] = 0.8
    lc["gsc_bin_index"][55:60] = 0; lc["sextractor_number"][55:60] = 0   # non-detection
    cl = an.clean_lightcurve(lc)
    assert len(cl["t"]) == 100 - 5 * 10 - 5 - 5
    assert np.all(np.diff(cl["t"]) >= 0)


def test_unknown_series_kept():
    lc = fake_lc(50); lc["series"][:] = "rh"
    assert len(an.clean_lightcurve(lc)["t"]) == 50


def test_jd2yr():
    assert abs(an.jd2yr(2451544.5) - 2000.0) < 1e-9 and abs(an.jd2yr(2411368.58) - 1890.0) < 0.01


def test_mad_sigma():
    x = np.random.default_rng(1).normal(0, 0.2, 5000)
    assert abs(an.mad_sigma(x) - 0.2) < 0.01
    assert abs(an.mad_sigma(np.r_[x, np.full(100, 9.0)]) - 0.2) < 0.02   # robust to outliers


def test_trend_recovered():
    t = np.sort(np.random.default_rng(2).uniform(1890, 1990, 600)); r = 0.004 * (t - 1940) + np.random.default_rng(3).normal(0, 0.1, 600)
    sl, se, nb = an.binned_trend(t, r)
    assert abs(sl - 0.004) < 5 * max(se, 1e-4) and abs(sl - 0.004) < 0.001


def test_no_trend_flat():
    t = np.sort(np.random.default_rng(4).uniform(1890, 1990, 600)); r = np.random.default_rng(5).normal(0, 0.1, 600)
    sl, se, nb = an.binned_trend(t, r)
    assert abs(sl) < 0.001


def test_find_runs():
    r = np.zeros(40); r[10:15] = 0.8
    ser = np.array(["a", "i"] * 20)
    runs = an.find_runs(r, ser)
    assert runs == [(10, 15, 1, 2)]
    r2 = np.zeros(40); r2[10:13] = 0.8
    assert an.find_runs(r2, ser) == []             # too short
    r3 = np.zeros(40); r3[10:14] = [0.8, -0.8, 0.8, -0.8]
    assert an.find_runs(r3, ser) == []             # alternating sign is not an episode


def test_plate_offsets_removes_plate_systematics():
    rng = np.random.default_rng(6); plates = [f"p{i}" for i in range(80)]
    off = rng.normal(0, 0.3, 80)
    stars = []
    for k in range(40):
        stars.append(dict(g=12.0, t=np.linspace(1900, 1980, 80), m=12 + off + rng.normal(0, 0.05, 80),
                          series=np.array(["a"] * 80), plate=np.array(plates)))
    an.plate_offsets(stars)
    assert np.std(stars[0]["r"]) < 0.1


def test_classify_requires_series_support_and_threshold():
    base = dict(n_clean=200, n_series10=3, z_slope=8, change_span=0.5, slope_per_century=1.0, slope_err_per_century=0.1,
                sup_trend=2, sup_scatter=0, z_level=0, level_minus_apass=0, n_1980s=0, ep_z=0, ep_len=0, ep_amp=0,
                ep_nseries=0, z_sigma=0, amp_p95_p5=0.1)
    assert an.classify(base, "binned") == ["TREND_FADE"]
    assert an.classify({**base, "sup_trend": 1}, "binned") == []
    assert an.classify({**base, "z_slope": 4.9}, "binned") == []
    assert an.classify({**base, "change_span": 0.2}, "binned") == []
    assert an.classify({**base, "n_series10": 1}, "binned") == []
    assert an.classify({**base, "slope_per_century": -1.0}, "binned") == ["TREND_BRIGHTEN"]


def test_classify_v2_trend_rule():
    base = dict(n_clean=200, n_series10=3, t_first=1890.0, t_last=1989.0, z_wt=8, wslope_per_century=0.5, wslope_t=6.0,
                jk_n=3, jk_ok=3, sup_trend=0, wsup_trend=0, z_level=0, n_1980s=0, ep_z=0, ep_len=0, ep_amp=0,
                ep_nseries=0, z_sigma=0, amp_p95_p5=0.1)
    assert an.TREND_METHOD == "w_t_rate_jk"
    assert an.classify(base) == ["TREND_FADE"]
    assert an.classify({**base, "wslope_per_century": -0.5}) == ["TREND_BRIGHTEN"]
    assert an.classify({**base, "z_wt": 4.9}) == []
    assert an.classify({**base, "wslope_per_century": 0.19}) == []
    assert an.classify({**base, "wslope_t": 2.9}) == []
    assert an.classify({**base, "jk_ok": 2}) == []
    assert an.classify({**base, "jk_n": 1, "jk_ok": 1}) == []
    assert an.classify({**base, "n_series10": 1}) == []


def test_frozen_md_matches_code():
    txt = open(os.path.join(os.path.dirname(__file__), "..", "FROZEN.md")).read()
    for name in ["Z_CAND", "EP_MIN_RUN", "EP_MIN_OFF", "TREND_MIN_CHANGE", "LEVEL_MIN_DIFF", "AMP_MIN", "MIN_CLEAN",
                 "MIN_SERIES_SUPPORT", "LIMMAG_MARGIN", "MIN_SERIES_PTS", "TREND_MIN_RATE", "TREND_T_MIN", "JK_T_MIN",
                 "TREND_CLUSTER_YR", "HUBER_C", "DEFAULT_SIG"]:
        m = re.search(rf"{name}\s*=\s*([0-9.]+)", txt)
        assert m is not None, name
        assert float(m.group(1)) == float(getattr(an, name)), name
    assert str(an.AFLAG_BAD) in txt and str(an.BFLAG_BAD) in txt
    assert f"TREND_METHOD = {an.TREND_METHOD}" in txt and an.TREND_METHOD in an.TREND_METHODS


def test_frozen_md_lists_code_sha():
    import hashlib
    d = os.path.join(os.path.dirname(__file__), "..")
    h = hashlib.sha256()
    for f in ("analysis.py", "run_shard.py", "catalogs.py", "dasch_api.py", "dasch_series.py"): h.update(open(os.path.join(d, f), "rb").read())
    listed = re.findall(r"(?:frozen|deviation)_code_sha:\s*([0-9a-f]{16})", open(os.path.join(d, "FROZEN.md")).read())
    assert h.hexdigest()[:16] in listed, "code changed after freezing: add a deviation_code_sha entry to FROZEN.md"


def test_score_star_flags_injected_fade():
    rng = np.random.default_rng(8); stars = []
    for k in range(60):
        t = np.sort(rng.uniform(1890, 1990, 300)); ser = rng.choice(["a", "i", "mc"], 300)
        stars.append(dict(g=12.0, t=t, m=12 + rng.normal(0, 0.1, 300), e=np.full(300, 0.1), series=ser,
                          plate=np.array([f"{s}{i}" for i, s in enumerate(ser)]), modern=dict(apass=12.0), source_id=k))
    st2, metrics, table, ctx = an.analyse_field(stars)
    assert sum(bool(m["classes"]) for m in metrics) <= 3
    s = dict(stars[0]); s["m"] = s["m"] + 1.0 * (s["t"] - 1890) / 100
    assert "TREND_FADE" in an.score_star(s, ctx)["classes"]


def test_healpix_source_id_range():
    # a Gaia DR3 source_id encodes its level-12 nested pixel: sid // 2**35 ; level-6 pixel = that // 4096
    sid = 1198491283713804928
    pix6 = (sid // 2 ** 35) // 4096
    lon, lat = cat.HP.healpix_to_lonlat(pix6)
    assert 0 <= pix6 < 12 * 64 * 64


def test_gaia_v_sane():
    v = cat.gaia_v(12.0, 0.8)
    assert 12.0 < v < 12.8


def test_parse_vsx():
    txt = "#h\nName\tRAJ2000\tDEJ2000\tType\tmax\tl_min\tmin\tPeriod\n\t\t\t\t\t\t\t\n----\t---\t---\t---\t---\t---\t---\t---\nFoo\t10.1\t20.2\tM\t8.0\t\t14.0\t300.0\nBar\t10.2\t20.2\tROT\t12.0\t(\t0.3\t\n"
    df = cat.parse_vsx(txt)
    assert len(df) == 2 and df.Type[0] == "M" and df.amp[0] == 6.0 and abs(df.amp[1] - 0.3) < 1e-9


def test_crossmatch_propagation():
    import pandas as pd
    tg = pd.DataFrame(dict(ra=[10.0], dec=[20.0], pmra=[1000.0], pmdec=[0.0]))
    dec = 20.0; ra2000 = 10.0 - 1000 * 17.5 / 3.6e6 / np.cos(np.radians(dec))
    ap = pd.DataFrame(dict(ra_deg=[ra2000, 11.0], dec_deg=[20.0, 20.0]))
    mi, amb = rs.crossmatch(tg, ap)
    assert mi[0] == 0


def test_parse_lc_blanks():
    head = ",".join(LC_COLS)
    row = ",".join(["2411368.5", "a", "1", "0", "0", "15", "12.1", "", "11", "0", "0", "0", "7", "3", "", "2.0", "5", "1", "1"])
    d = parse_lc([head, row])
    assert d["magcal_magdep"][0] == 12.1 and np.isnan(d["magcal_magdep_rms"][0]) and d["series"][0] == "a"


def test_mag_consistency():
    assert rs.mag_consistent(13.0, 1.0, 14.4)          # B ~ G + 1.3 for a K star
    assert not rs.mag_consistent(11.3, 0.9, 13.75)     # wrong APASS source
    assert rs.mag_consistent(13.0, np.nan, 20.0)       # no colour: cannot test


# ---- v2 trend estimator (Dec 2026)
def _sparse_late(seed, slope=0.0, n_early=250, n_late=12, noise=0.12):
    rng = np.random.default_rng(seed)
    t = np.r_[rng.uniform(1890, 1950, n_early), rng.uniform(1970, 1990, n_late)]; t.sort()
    r = slope * (t - 1940) + rng.normal(0, noise, len(t))
    return t, r, np.full(len(t), noise)


def test_weighted_trend_recovers_slope_and_uses_sparse_late_plates():
    t, r, s = _sparse_late(11, slope=0.006)
    b, e, tt = an.weighted_trend(t, r, s)
    assert abs(b - 0.006) < 4 * e and e < 0.002 and tt > 3
    sl, se, nb = an.binned_trend(t, r)       # the v1 estimator drops 2-yr bins with < 3 points (most late plates)
    assert e < se


def test_weighted_trend_flat_and_error_calibrated():
    ts = []
    for k in range(200):
        t, r, s = _sparse_late(100 + k)
        ts.append(an.weighted_trend(t, r, s)[2])
    ts = np.array(ts)
    assert abs(np.median(ts)) < 0.3 and 0.6 < an.mad_sigma(ts) < 1.6


def test_weighted_trend_resists_outliers():
    t, r, s = _sparse_late(12, slope=0.0)
    r = r.copy(); r[:15] += 3.0                       # a few wild early points
    b, e, tt = an.weighted_trend(t, r, s)
    assert abs(tt) < 4


def test_weighted_trend_degenerate():
    assert np.isnan(an.weighted_trend(np.arange(5.0), np.zeros(5), np.ones(5))[0])
    assert np.isnan(an.weighted_trend(np.full(50, 1900.0), np.zeros(50), np.ones(50))[0])


def test_jackknife_rejects_a_single_series_offset():
    rng = np.random.default_rng(13)
    t = np.r_[rng.uniform(1890, 1950, 200), rng.uniform(1970, 1990, 60)]
    ser = np.array(["a"] * 200 + ["dnb"] * 60)
    r = np.r_[rng.normal(0, 0.1, 200), rng.normal(0.5, 0.1, 60)]     # zero-point step between two series
    s = np.full(len(t), 0.1)
    b, e, tt = an.weighted_trend(t, r, s)
    assert tt > 3                                                   # the plain fit sees a "trend"
    n, ok, tmin = an.jackknife_series(t, r, ser, s, b)
    assert n == 2 and ok < n                                        # dropping either series kills it


def test_jackknife_keeps_a_real_trend():
    rng = np.random.default_rng(14)
    t = np.sort(rng.uniform(1890, 1990, 400)); ser = rng.choice(["a", "mc", "i"], 400)
    r = 0.008 * (t - 1940) + rng.normal(0, 0.1, 400); s = np.full(400, 0.1)
    b, e, tt = an.weighted_trend(t, r, s)
    n, ok, tmin = an.jackknife_series(t, r, ser, s, b)
    assert n == 3 and ok == 3 and tmin > an.JK_T_MIN


def test_trend_checks_v2_methods():
    base = dict(n_clean=200, n_series10=3, t_first=1890.0, t_last=1990.0, z_slope=0, change_span=0, slope_per_century=0,
                slope_err_per_century=1, sup_trend=0, wslope_per_century=0.5, wslope_t=6.0, z_wslope=6, z_wt=6, wsup_trend=2,
                jk_n=3, jk_ok=3, sup_scatter=0, z_level=0, level_minus_apass=0, n_1980s=0, ep_z=0, ep_len=0, ep_amp=0,
                ep_nseries=0, z_sigma=0, amp_p95_p5=0.1)
    assert an.classify(base, "binned") == []
    for meth in an.TREND_METHODS:
        if an.TREND_METHODS[meth]["sup"] == "old": continue
        assert an.classify(base, meth) == ["TREND_FADE"], meth
        assert an.classify({**base, "wslope_per_century": -0.5}, meth) == ["TREND_BRIGHTEN"], meth
        assert an.classify({**base, "wslope_t": 2.9}, meth) == [], meth
    assert an.classify({**base, "z_wt": 4.9}, "w_t_rate_jk") == []
    assert an.classify({**base, "jk_ok": 2}, "w_t_rate_jk") == []
    assert an.classify({**base, "jk_n": 1, "jk_ok": 1}, "w_t_rate_jk") == []
    assert an.classify({**base, "wslope_per_century": 0.19}, "w_t_rate_w") == []
    assert an.classify({**base, "wsup_trend": 1}, "w_t_rate_w") == []
    assert an.classify({**base, "z_wslope": 4.9}, "w_slope_rate_w") == []


def test_gaia_pixel_falls_back_to_bulk_files(monkeypatch):
    import catalogs as C, pandas as pd
    def boom(*a, **k): raise RuntimeError("HTTP 500")
    monkeypatch.setattr(C.requests, "post", boom); monkeypatch.setattr(C.time, "sleep", lambda s: None); monkeypatch.setattr(C, "_ARI_DOWN", False)
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "dr4bulk")); import dr4bulk
    seen = {}
    def fake(table, lo, hi, cols, folder):
        seen.update(table=table, lo=lo, hi=hi)
        return pd.DataFrame({"source_id": [lo, lo, lo + 1, hi], "ra": 1.0, "dec": -1.0, "pmra": 0.0, "pmdec": 0.0,
                             "phot_g_mean_mag": [10.0, 10.0, 17.0, 12.0], "bp_rp": 0.5, "ruwe": 1.0, "extra": 0})
    monkeypatch.setattr(dr4bulk, "table_rows", fake)
    d = C.gaia_pixel(5, gmax=16.0)
    lo = 5 * 4096 * 2 ** 35
    assert seen == {"table": "GaiaSource", "lo": lo, "hi": 6 * 4096 * 2 ** 35 - 1}
    assert list(d.source_id) == [lo, 6 * 4096 * 2 ** 35 - 1] and "extra" not in d


def test_parse_vsx_rejects_error_page_and_vsx_cone_tries_next_mirror(monkeypatch):
    import pytest
    with pytest.raises(ValueError): cat.parse_vsx("<html><body>Service unavailable</body></html>")
    good = "Name\tRAJ2000\tDEJ2000\tType\tmax\tl_min\tmin\tPeriod\n----\t---\t---\t---\t---\t---\t---\t---\nV1\t10.0\t-40.0\tEW\t12.0\t\t12.5\t0.3"
    calls = []
    class R:
        def __init__(self, t): self.text = t
        def raise_for_status(self): pass
    def get(url, params=None, timeout=None):
        calls.append(url); return R("<html>down</html>" if len(calls) == 1 else good)
    monkeypatch.setattr(cat.requests, "get", get); monkeypatch.setattr(cat.time, "sleep", lambda s: None)
    df = cat.vsx_cone(10.0, -40.0, 0.1)
    assert calls == cat.VSX_MIRRORS and list(df.Name) == ["V1"] and abs(df.amp.iloc[0] - 0.5) < 1e-9


def test_evidence_uses_frozen_trend_fit():
    import types, run_shard
    r = types.SimpleNamespace(classes="TREND_FADE", wslope_per_century=0.45, wslope_err_per_century=0.1, wslope_t=4.5,
                              z_wt=6.2, jk_ok=3, jk_n=3, slope_per_century=float("nan"))
    ev = run_shard.evidence(r)
    assert "+0.45" in ev and "3/3" in ev and "nan" not in ev
