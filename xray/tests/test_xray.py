import os, sys
import numpy as np, pandas as pd, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import common as C, spec


def test_xmatch_nearest_and_radius():
    ra2 = np.array([10.0, 10.001, 200.0]); dec2 = np.array([5.0, 5.0, -20.0])
    idx, sep = C.xmatch([10.0003], [5.0], ra2, dec2, 3.0)
    assert idx[0] == 0 and abs(sep[0] - 0.0003 * np.cos(np.radians(5)) * 3600) < 1e-3
    idx, sep = C.xmatch([10.0], [5.1], ra2, dec2, 3.0)
    assert not np.isfinite(sep[0])


def test_xmatch_ra_wrap():
    idx, sep = C.xmatch([359.9999], [0.0], np.array([0.0001]), np.array([0.0]), 3.0)
    assert idx[0] == 0 and sep[0] < 1.0


def _lc(period, amp, n=300, seed=0, T=1500):
    r = np.random.default_rng(seed); t = np.sort(r.uniform(58000, 58000 + T, n)); e = np.full(n, 0.05)
    return t, 18 + amp * np.sin(2 * np.pi * t / period) + r.normal(0, 0.05, n), e


@pytest.mark.parametrize("period", [0.0912, 0.137, 0.35])
def test_period_recovered(period):
    t, y, e = _lc(period, 0.3)
    m = C.lc_metrics(t, y, e)
    assert C.period_match(m["period_d"], period) and "periodic" in C.lc_flags(m)


def test_white_noise_not_periodic():
    t, y, e = _lc(0.2, 0.0, seed=3)
    assert "periodic" not in C.lc_flags(C.lc_metrics(t, y, e))


def test_period_match_harmonics():
    assert C.period_match(0.1, 0.2) and C.period_match(0.4, 0.2) and C.period_match(0.2, 0.2)
    assert not C.period_match(0.15, 0.2) and not C.period_match(np.nan, 0.2)


def test_alias():
    assert C.is_alias(1.003) and C.is_alias(2.0) and not C.is_alias(7.31)
    assert C.is_alias(1 / 1.0351) and C.is_alias(1 / 0.9673) and not C.is_alias(1 / 0.5175)   # deviation 2: hard lunar windows only


def test_outburst_flag():
    t, y, e = _lc(0.2, 0.0, n=400, seed=1); y = y.copy(); y[::40] -= 2.5; y[1::40] -= 2.4; y[2::40] -= 2.3
    assert "outburst" in C.lc_flags(C.lc_metrics(t, y, e))


def test_single_outlier_is_not_outburst():
    t, y, e = _lc(0.2, 0.0, n=400, seed=2); y = y.copy(); y[7] -= 3.0
    assert "outburst" not in C.lc_flags(C.lc_metrics(t, y, e))


def test_verdict_logic():
    assert C.verdict_from_evidence(0, False, False) == "NEW"
    assert C.verdict_from_evidence(1, False, False) == "KNOWN"
    assert C.verdict_from_evidence(0, True, False) == "UNVERIFIED"
    assert C.verdict_from_evidence(2, True, False) == "KNOWN"   # a hit beats a failed service
    assert C.verdict_from_evidence(0, False, True) == "KNOWN"


def _row(**k):
    base = dict(clean=True, bestCTP=True, DET_LIKE_0=20., GDR3_source_id_1=1, NWAY_p_any=.9, NWAY_p_i=.9, NWAY_match_flag=1, AGN=False, exgal=False,
                HECATE=False, FLAG_OPT=False, GDR3_PQSO=0., GDR3_PGal=0., zspec_compilation=np.nan, LII=250., GDR3_parallax=5., GDR3_parallax_error=.1,
                GDR3_phot_g_mean_mag=18., GDR3_bp_rp=0.2, ML_FLUX_1=2e-13, GDR3_pmra_in=3., GDR3_pmra_error=.1, GDR3_pmdec=3., GDR3_pmdec_error=.1)
    base.update(k); return base


def test_selection_thresholds():
    d = pd.DataFrame([_row(), _row(DET_LIKE_0=5.), _row(NWAY_p_any=.1), _row(GDR3_PQSO=.9, GDR3_parallax_error=5.), _row(GDR3_PQSO=.9), _row(LII=90.),
                      _row(GDR3_bp_rp=1.5, GDR3_phot_g_mean_mag=12., GDR3_parallax=20., ML_FLUX_1=1e-14)])
    s = C.select(d)
    assert list(s.selected) == [True, False, False, False, True, False, False]   # row 4: QSO-like but strong parallax -> kept; row 3: weak parallax -> dropped


def test_frozen_values():
    assert C.F["DET_LIKE_MIN"] == 8.0 and C.F["P_ANY_MIN"] == 0.3 and C.F["BELOW_MS_MIN"] == 1.0
    txt = open(os.path.join(os.path.dirname(__file__), "..", "FROZEN.md")).read()
    for k, v in C.F.items(): assert f"{k} = {v}" in txt, k


def test_emission_measure():
    w = np.arange(3600, 9800, 1.0); f = np.ones_like(w); iv = np.full_like(w, 400.)
    em = f + 3 * np.exp(-0.5 * ((w - 6562.8) / 4) ** 2) + 1.2 * np.exp(-0.5 * ((w - 4685.7) / 4) ** 2)
    r = spec.measure(w, em, iv); assert r["Halpha"][0] < -20 and spec.emission_verdict(r) == "Balmer+HeII"
    ab = f - 0.5 * np.exp(-0.5 * ((w - 6562.8) / 8) ** 2); assert spec.emission_verdict(spec.measure(w, ab, iv)) == ""
