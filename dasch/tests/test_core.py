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
    assert an.classify(base) == ["TREND_FADE"]
    assert an.classify({**base, "sup_trend": 1}) == []
    assert an.classify({**base, "z_slope": 4.9}) == []
    assert an.classify({**base, "change_span": 0.2}) == []
    assert an.classify({**base, "n_series10": 1}) == []
    assert an.classify({**base, "slope_per_century": -1.0}) == ["TREND_BRIGHTEN"]


def test_frozen_md_matches_code():
    txt = open(os.path.join(os.path.dirname(__file__), "..", "FROZEN.md")).read()
    for name in ["Z_CAND", "EP_MIN_RUN", "EP_MIN_OFF", "TREND_MIN_CHANGE", "LEVEL_MIN_DIFF", "AMP_MIN", "MIN_CLEAN",
                 "MIN_SERIES_SUPPORT", "LIMMAG_MARGIN", "MIN_SERIES_PTS"]:
        m = re.search(rf"{name}\s*=\s*([0-9.]+)", txt)
        assert m is not None, name
        assert float(m.group(1)) == float(getattr(an, name)), name
    assert str(an.AFLAG_BAD) in txt and str(an.BFLAG_BAD) in txt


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
