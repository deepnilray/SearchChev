import os, sys
import numpy as np, pandas as pd, pytest
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
import core as C


def sim(cls, P, n=600, span=2500.0, noise=0.02, seed=0, t0=58300.0, sec=0.3, width=0.02):
    rng = np.random.default_rng(seed)
    t = np.sort(t0 + rng.uniform(0, span, n))
    ph = np.mod((t - t0) / P, 1.0)
    if cls == "ECL":     # primary eclipse at phase 0 (depth 0.6), secondary at 0.5 (0.3), width 0.08
        m = 18 + 0.6 * np.exp(-0.5 * (np.minimum(ph, 1 - ph) / width) ** 2) \
               + sec * np.exp(-0.5 * ((ph - 0.5) / width) ** 2)
    else:                # RRab-like: maximum at phase 0, decline to 0.85, steep (continuous) rise to 1
        dec_ = 18 - 0.8 * np.exp(-ph / 0.25)
        lo = 18 - 0.8 * np.exp(-0.85 / 0.25)
        m = np.where(ph < 0.85, dec_, lo + (17.2 - lo) * (ph - 0.85) / 0.15)
    e = np.full(n, noise)
    return t, m + rng.normal(0, noise, n), e, t0


@pytest.mark.parametrize("cls,P", [("ECL", 0.8731), ("RR", 0.5623)])
def test_fit_recovers_period_and_event(cls, P):
    t, m, e, t0 = sim(cls, P)
    f = C.fit_star(t, m, e, cls)
    assert f is not None
    assert abs(f["P"] - P) < 5 * np.sqrt(f["cov"][0, 0]) + 1e-6
    kind = "faint" if cls == "ECL" else "bright"
    phi, dur, dm = C.event_shape(f["c"], kind)
    n = int(round((60000.0 - f["tref"]) / f["P"] - phi))
    tev, s = C.event_time_sigma(f, kind, n, phi)
    true = t0 + np.round((tev - t0) / P) * P
    assert abs(tev - true) < max(5 * s, 0.01 * P)
    assert (dm > 0.4) if cls == "ECL" else (dm < -0.3)
    assert 0 < dur < 0.5


def test_eclipse_prefers_true_period_over_half():
    t, m, e, _ = sim("ECL", 1.2345, seed=3)
    f = C.fit_star(t, m, e, "ECL")
    assert abs(f["P"] / 1.2345 - 1) < 1e-3


@pytest.mark.parametrize("sec", [0.0, 0.04])
def test_detached_eclipse_weak_secondary_keeps_period(sec):
    t, m, e, _ = sim("ECL", 2.3456, n=900, seed=5, sec=sec, width=0.006)
    f = C.fit_star(t, m, e, "ECL")
    assert f is not None and abs(f["P"] / 2.3456 - 1) < 1e-3


def test_backtest_z_is_order_one():
    zs = []
    for s in range(12):
        t, m, e, _ = sim("RR", 0.61 + 0.01 * s, seed=10 + s, n=900)
        r = C.backtest_z(t, m, e, "RR")
        assert r is not None
        zs.append(r["z"])
    assert np.median(np.abs(zs)) < 3.0


def test_calibration_factor():
    assert np.isnan(C.calibration_factor([1.0] * 5))
    assert C.calibration_factor(np.zeros(50)) == 1.0
    assert abs(C.calibration_factor(np.full(50, 3.29)) - 2.0) < 1e-6


def test_events_window_and_times():
    t, m, e, t0 = sim("ECL", 0.8731)
    f = C.fit_star(t, m, e, "ECL")
    ev = C.events_in_window(f, "faint", 120.0, -10.0)
    assert len(ev) >= 60
    for x in ev:
        assert x["t_lo_tai"] < x["t_center_tai"] < x["t_hi_tai"]
        assert x["expected_sign"] == -1
        assert x["t_hi_tai"] >= C.W0_MJD_UTC and x["t_lo_tai"] <= C.W1_MJD_UTC + 1


def test_helio_correction_size():
    d = abs(C.helio_to_geo_utc(61400.0, 120.0, -10.0) - 61400.0) * 1440
    assert 0 < d < 8.4


def test_visit_times_and_scoring():
    other = pd.DataFrame(dict(object_id=[1, 2, 3, 4, 1, 1, 7], mjd_tai=[61400.0, 61400.0001, 61400.0002, 61400.0003,
                                                                          61401.0, 61401.0001, 61402.0]))
    v = C.visit_times(other)          # 61401: one object twice, 61402: one object -> not visits
    assert len(v) == 1 and abs(v[0] - 61400.00015) < 1e-4
    ev = dict(t_lo_tai=61399.9, t_hi_tai=61400.1, expected_sign=-1)
    src = pd.DataFrame(dict(mjd_tai=[61400.0], flux=[-500.0]))
    assert C.score_event(ev, src, v) == (True, True)
    assert C.score_event(ev, src.assign(flux=[500.0]), v) == (True, False)
    assert C.score_event(ev, src.iloc[:0], np.array([])) == (False, False)


def test_association():
    star = dict(ra=120.0, dec=-10.0, pmra=300.0, pmdec=0.0, ref_epoch=2017.5)
    mjd = 61400.0
    ra, de = C.propagate(120.0, -10.0, 300.0, 0.0, 2017.5, mjd)
    assert C.sep_arcsec(120.0, -10.0, ra, de) > 2.5          # ~9.5 yr x 0.3"/yr
    src = pd.DataFrame(dict(ra=[ra, 120.0], dec=[de, -10.0], mjd_tai=[mjd, mjd], flux=[100.0, 100.0],
                            flux_err=[10.0, 10.0]))
    assert list(C.associated(star, src)) == [True, False]
    assert list(C.associated(star, src.assign(flux_err=[50.0, 50.0]))) == [False, False]


def test_wilson():
    p, lo, hi = C.wilson(5, 10)
    assert p == 0.5 and lo < 0.5 < hi
    assert np.isnan(C.wilson(0, 0)[0])


def test_score_end_to_end(tmp_path):
    import json, score
    t, m, e, t0 = sim("ECL", 0.8731)
    f = C.fit_star(t, m, e, "ECL")
    ev = pd.DataFrame([dict(star_id="S1", cls="ECL", median_r=18.1, P=f["P"], **x)
                       for x in C.events_in_window(f, "faint", 120.0, -10.0, w0=C.W0_MJD_UTC - 30, w1=C.W1_MJD_UTC + 30)])
    ev = C.finalize_events(ev, {"ECL": 1.0})
    ev.insert(0, "event_id", [f"E{i}" for i in range(len(ev))])
    ev["gal_b"], ev["ecl_lat"], ev["dec"] = 30.0, -30.0, -10.0
    assert ev.qualified.sum() > 20
    st = pd.DataFrame([dict(star_id="S1", ra=120.0, dec=-10.0, pmra=0.0, pmdec=0.0, ref_epoch=2017.5, P=f["P"],
                            tref_hmjd=f["tref"], coef_r=json.dumps(list(f["c"])), tile=1, median_r=18.1)])
    ct = pd.DataFrame([dict(star_id="K1", ra=121.0, dec=-10.0, pmra=0.0, pmdec=0.0, ref_epoch=2017.5, tile=1,
                            median_r=18.0, paired_star_id="S1")])
    q = ev[ev.qualified]
    cw = q[["event_id", "t_lo_tai", "t_hi_tai", "expected_sign", "duration_d", "dm_r"]].assign(star_id="K1", paired_star_id="S1")
    pkg = tmp_path / "pkg"; pkg.mkdir(); cache = tmp_path / "cache"; cache.mkdir()
    for n, d in (("predictions_stars", st), ("predictions_events", ev), ("controls", ct), ("control_windows", cw)):
        d.to_csv(pkg / f"{n}.csv", index=False)
    e1, e2 = q.iloc[0], q.iloc[1]
    v1, v2 = float(e1.t_center_tai), float(e2.t_center_tai)
    src = pd.DataFrame(dict(star_id=["S1", "S1", "K1"], object_id=[9, 9, 8], ra=[120.0, 120.0, 121.0],
                            dec=[-10.0, -10.0, -10.0], mjd_tai=[v1, v2, v1], band=["r", "r", "r"],
                            flux=[-1000.0, 1000.0, 500.0], flux_err=[10.0, 10.0, 10.0]))
    nb = pd.DataFrame(dict(star_id=["S1"] * 4 + ["K1"] * 2, object_id=[1, 2, 1, 2, 3, 4],
                           mjd_tai=[v1, v1, v2, v2, v1, v1]))
    src.to_csv(cache / "star_sources.csv", index=False); nb.to_csv(cache / "neighbour_epochs.csv", index=False)
    score.main(str(pkg), str(cache), str(tmp_path / "out"))
    r = json.load(open(tmp_path / "out" / "results.json"))
    assert r["C_observed"]["n"] == 2 and r["C_observed"]["k"] == 1        # wrong sign at the second event
    assert r["control_per_visit_false_alert"]["k"] == 1 and r["control_per_visit_false_alert"]["n"] == 1
    assert r["stars_not_fetched"] == 0
