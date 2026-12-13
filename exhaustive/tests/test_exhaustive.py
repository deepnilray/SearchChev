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
    table = c8.add_tails(c8.reference_table(ref), rows)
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


def test_lunar_rule_same_everywhere():
    """Deviation 2 for the ZTF channels (realsky, exhaustive, xray); the Gaia-only channels 3 and 12 (dr4bulk) are exempt
    (DECISIONS.md, 13 Dec 2026): dr4bulk keeps its frozen code, which rejects Gaia's own scanning-law aliases instead."""
    import importlib.util, lunar_alias as L
    def load(name, path):
        spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, path)); m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m); return m
    d4 = load("dr4bulk_mod", "dr4bulk/dr4bulk.py"); xc = load("xray_common", "xray/common.py")
    for p in (1.0350, 1.0351, 0.9673, 29.53, 29.6, 1.0351 * 1.004):           # hard windows: rejected in every ZTF channel
        assert L.lunar_class(p) == "HARD" and is_alias(p) and xc.is_alias(1 / p), p
    for p in (0.3450, 0.5175, 0.3224, 0.4836, 2.0701, 1.9345, 3.1052, 9.8435, 14.765, 59.06, 88.59):   # harmonics: flagged, not hard
        assert L.lunar_class(p) == "HARMONIC" and not is_alias(p) and not xc.is_alias(1 / p), p
        assert L.lunar_verdict(p)[0] == "LUNAR_HARMONIC" and not L.lunar_reject(p)
    for p in (3.7, 0.37, 12.3, 1.0351 * 1.006, 45.0, float("nan"), -1.0035, 1.0):
        assert L.lunar_class(p) == "", p
    # Gaia-only: no lunar window, scanning-law aliases (6 h spin and harmonics, 63 d precession, 1 d, 1 yr) rejected
    assert "LUNAR" not in open(os.path.join(ROOT, "dr4bulk", "dr4bulk.py")).read().upper()
    assert d4.alias_flag(1 / 1.0351) == "" and d4.alias_flag(1 / 29.53) == ""
    assert d4.alias_flag(4.0) != "" and d4.alias_flag(8.0) != "" and d4.alias_flag(1 / 63.0) == "63d"   # 4 and 8 c/d: 6 h spin
    assert d4.alias_flag(1.0) == "1d" and is_alias(1.0)


def _rrc():
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    import json
    return pd.read_csv(os.path.join(d, "lunar_rrc.csv")), json.load(open(os.path.join(d, "lunar_rrc.json")))


def test_lunar_real_rrc_near_0345_survives():
    """Real star: Gaia DR3 2556184940522377216, an RRc (Gaia DR3 SOS) with P = 0.34381 d, inside the 0.345 d window, and its
    546-epoch ZTF r light curve (make_lunar_fixture.py, run 49007083089).  At build: rho 0.048, p 0.26, kept."""
    import lunar_alias as L
    lc, meta = _rrc()
    p = meta["ztf_ls_period"]
    assert L.lunar_class(p) == "HARMONIC" and abs(p / meta["gaia_dr3_p1_o"] - 1) < 0.002
    v, r = L.lunar_verdict(p, lc.mjd.values, lc.mag.values, lc.magerr.values)
    assert v == "LUNAR_HARMONIC" and not L.lunar_reject(p, lc.mjd.values, lc.mag.values, lc.magerr.values), r
    assert not is_alias(p)


def test_lunar_artefact_rejected():
    """Artefact: on the same real ZTF epochs, a constant star whose scatter grows with moonlight beyond its stated
    errors, tested at the 0.345 d harmonic, must be rejected.  A faint star whose stated errors grow with the moonlight
    exactly as its scatter does must be kept, and so must moon-independent noise."""
    import lunar_alias as L
    lc, _ = _rrc()
    t = lc.mjd.values; rng = np.random.default_rng(345)
    s = 0.01 + 0.08 * L.lunar_illumination(t); flat = np.full(len(t), 0.02)
    m = 17.0 + rng.normal(0, 1, len(t)) * s
    v, r = L.lunar_verdict(0.3450, t, m, flat)
    assert v == "LUNAR_HARMONIC_REJECTED" and r["lunar_rho"] >= L.LUNAR_R_MIN and r["lunar_p"] < L.LUNAR_P_MAX, r
    assert L.lunar_reject(0.3450, t, m, flat) and L.lunar_reject(1.0351, t, m, flat)
    assert L.lunar_verdict(0.3450, t, m, s)[0] == "LUNAR_HARMONIC"                # honest errors: kept
    m0 = 17.0 + rng.normal(0, 0.03, len(t))                                       # moon-independent noise: kept
    assert L.lunar_verdict(0.3450, t, m0, flat)[0] == "LUNAR_HARMONIC"
    assert np.allclose(L.lunar_illumination(t + 2400000.5), L.lunar_illumination(t))   # JD input converted


# ------------------------------------------------------------------ channel 1b ---
def _gaia_frame():
    return pd.DataFrame(dict(
        vari_id=[np.nan, np.nan, 5.0, 6.0, 7.0, 8.0, np.nan, 9.0],
        phot_variable_flag=["", "NON_VARIABLE", "NON_VARIABLE", "POSSIBLE", "VARIABLE", None, "VARIABLE", ""],
        ruwe=[1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0]))


def test_1b_targets_complement_channel1():
    import realsky as R
    g = _gaia_frame()
    a, b = R.target_mask(g, "ch1").values, R.target_mask(g, "ch1b").values
    assert list(a) == [True, True, False, False, False, False, False, False]
    assert list(b) == [False, False, True, True, False, True, False, False]
    assert not (a & b).any()
    # together: every non-VARIABLE star with RUWE < 1.4
    unflagged = (g.phot_variable_flag.astype(str) != "VARIABLE") & (g.ruwe < 1.4)
    assert list(a | b) == list(unflagged)
    try:
        R.target_mask(g, "ch2"); assert False
    except ValueError:
        pass


def test_1b_decide_no_features():
    import realsky as R
    t, m, e = ztf_like()
    assert R.ch1_decide(None, t, m, e, clf=None, thr=0.5) is None
    assert R.ch1_decide({}, t, m, e, clf=None, thr=0.5) is None


def test_1b_tiles_fresh_and_deterministic():
    import ch01b
    man = dict(search=[dict(id=i, rows=2e5, dec=10.0, b=40.0) for i in range(60)])
    a, b = ch01b.tiles_1b(man), ch01b.tiles_1b(man)
    assert [t["id"] for t in a] == [t["id"] for t in b] and len(a) == 4
    used = {t["id"] for part in pilot_tiles(man) for t in part}
    assert not used & {t["id"] for t in a}


def test_1b_injection_and_period_match():
    import ch01b
    rng = np.random.default_rng(1)
    t, m, e = ztf_like()
    m2, p = ch01b.inject_sine(t, m, rng)
    assert 0.05 <= p["inj_period"] <= 50 and 0.01 <= p["inj_amp"] <= 0.3
    assert abs(np.ptp(m2 - m) - 2 * p["inj_amp"]) < 0.2 * p["inj_amp"] + 1e-3
    assert ch01b.period_match(2.0 * 1.005, 2.0) and ch01b.period_match(1.0, 2.0) and ch01b.period_match(4.0, 2.0)
    assert not ch01b.period_match(3.0, 2.0) and not ch01b.period_match(np.nan, 2.0)


def test_1b_rate():
    import ch01b
    proc = pd.DataFrame(dict(hit=[True, False, False, False]))
    assert ch01b.rate(100, 40, proc) == 0.4 * 0.25
    assert ch01b.rate(100, 0, proc.iloc[:0]) == 0.0
    assert ch01b.rate(100, 40, proc.iloc[:0]) is None
    assert ch01b.rate(0, 0, proc) is None


def test_1b_gate_matches_doc():
    import ch01b
    doc = open(os.path.join(ROOT, "exhaustive", "PILOT_GATES.md")).read()
    doc = doc[doc.index("## Channel 1b"):]
    doc = doc[:doc.index("\n## ", 5)] if "\n## " in doc[5:] else doc
    g = ch01b.GATE
    assert "<= 0.005" in doc and g["fpr_max"] == 0.005
    assert ">= 2000 processed" in doc and g["min_constants"] == 2000
    assert "semi-amplitude >= 0.05 mag and period 0.05-20 d" in doc and g["inj_cell"] in doc
    assert "period 0.05-20 d" in doc and "recovered >= 50%" in doc and g["inj_min"] == 0.5 and g["known_min"] == 0.5
    assert "(or half/double, 1%) >= 50%" in doc
    assert ">= 100 processed known stars" in doc and g["known_min_processed"] == 100
    assert ">= 200 injections with >= 100 processed" in doc and g["inj_min_n"] == 200 and g["inj_min_processed"] == 100


def test_1b_injection_rate_corrects_for_deadline():
    import ch01b
    df = pd.DataFrame(dict(cheap=[True] * 6 + [False] * 4, processed=[True, True, True, False, False, False] + [True] * 4,
                           recovered=[True, True, False, False, False, False] + [False] * 4))
    r, k = ch01b.inj_rate(df)
    assert k == 3 and abs(r - 0.6 * (2 / 3)) < 1e-12
    assert ch01b.inj_rate(df.iloc[:0]) == (None, 0)


# ------------------------------------------------------------- channel 8, version 2 ---
def test_event_stats_short_dip_and_burst():
    rows = [c8.stats(*ztf_like(seed=s)) for s in range(300)]
    table = c8.add_tails(c8.reference_table(pd.DataFrame(rows)), rows)
    thr = c8.threshold([c8.score(r, table) for r in rows], 0.01)
    t, m, e = ztf_like(seed=777)
    t0 = float(t[len(t) // 2])                                           # an observed night
    dip = m + 0.4 * np.exp(-0.5 * ((t - t0) / (3.0 / 2.355)) ** 2)          # 0.4 mag, FWHM 3 d
    r = c8.stats(t, dip, e)
    assert r["dip_ev"] > 5 and c8.score(r, table) > thr
    nights = np.unique(np.floor(t))
    i = int(np.where(np.diff(nights) <= 2)[0][len(nights) // 4])          # an observed night with another within 2 d
    tb = float(nights[i])                                                  # version 3 needs >= 2 nights in the event
    burst = m - 0.6 * np.exp(-np.clip(t - tb, 0, None) / 4.0) * (t >= tb)
    rb = c8.stats(t, burst, e)
    assert rb["burst_ev"] > 5 and c8.score(rb, table) > thr
    rn = c8.stats(t, m, e)
    assert rn["dip_ev"] < 6 and rn["burst_ev"] < 6


def test_event_stats_need_nights():
    t = np.sort(np.random.default_rng(0).uniform(0, 10, 100)); m = np.full(100, 15.0); e = np.full(100, 0.02)
    assert all(np.isnan(x) for x in c8.event_stats(t, m, e))


def test_event_stats_robust_to_common_night_offsets():
    # every night shifted by its own random offset (systematics): nightly z is rescaled, so no event stands out
    t, m, e = ztf_like(seed=11)
    off = np.random.default_rng(2).normal(0, 0.05, 4000)
    m2 = m + off[np.floor(t).astype(int)]
    d, b = c8.event_stats(*__import__("common").clean(t, m2, e))
    assert d < 8 and b < 8


def test_tiles_v2_fresh():
    import pilot, ch01b
    man = dict(search=[dict(id=i, rows=2e5, dec=10.0, b=40.0) for i in range(80)])
    dev, sealed = pilot.tiles_v2(man)
    ids = {t["id"] for t in dev + sealed}
    old = {t["id"] for part in pilot_tiles(man) for t in part} | {t["id"] for t in ch01b.tiles_1b(man)}
    assert len(dev) == 4 and len(sealed) == 2 and len(ids) == 6 and not ids & old


# ------------------------------------------------------------- channel 7, version 2 ---
def test_red_beta_white_and_red():
    t, m, e = clean(*ztf_like(seed=3))
    assert 1.0 <= c7.red_beta(t, m, e) < 1.3
    off = np.random.default_rng(4).normal(0, 0.06, 4000)
    m2 = m + off[np.floor(t).astype(int)]
    assert c7.red_beta(t, m2, e) > 2.0
    assert c7.red_beta(t[:5], m[:5], e[:5]) == 1.0


def test_night_share():
    t = np.array([10.2, 10.25, 20.2, 20.25, 30.2]); e = np.full(5, 0.02)
    assert abs(c7.night_share(t, np.array([16.3, 16.3, 16.3, 16.3, 16.3]), e, 16.0) - 0.4) < 1e-9
    assert c7.night_share(t[:2], np.array([16.3, 16.3]), e[:2], 16.0) == 1.0
    assert c7.night_share(t, np.full(5, 15.9), e, 16.0) == 1.0 and c7.night_share(t[:0], t[:0], t[:0], 16.0) == 1.0


def test_bls_v2_fields_and_single_night_rejected():
    t, m, e = ztf_like(seed=5)
    r = c7.bls(t, m, e)
    for k in ("snr_red", "beta", "max_night_frac"):
        assert k in r
    assert r["snr_red"] <= r["snr"] + 1e-9
    bad = dict(r, snr_red=99.0, max_night_frac=0.9, n_in=50, nights_in=5, duration=0.04, period=3.7, lunar="")
    good = dict(bad, max_night_frac=0.3)
    assert not c7.passes(bad, 7.0) and c7.passes(good, 7.0)


def test_per_duration_grid_coarser_for_long_durations():
    a, b = c7.frequency_grid(1800.0, 0.04), c7.frequency_grid(1800.0, 0.32)
    assert len(b) < len(a) / 6 and np.allclose(c7.frequency_grid(1800.0), a)


# ------------------------------------------------------------- channel 8, version 3 ---
def test_event_stats_ignore_one_bad_night():
    t, m, e = ztf_like(seed=21)
    nights = np.unique(np.floor(t)); bad = nights[len(nights) // 2]
    m2 = m + 1.0 * (np.floor(t) == bad)                       # one night 1 mag faint: bad photometry
    d, b = c8.event_stats(*__import__("common").clean(t, m2, e))
    assert d < 6 and b < 6
    two = nights[len(nights) // 2: len(nights) // 2 + 2]
    m3 = m + 0.3 * np.isin(np.floor(t), two)                  # two consecutive observed nights: an event
    d3, _ = c8.event_stats(*__import__("common").clean(t, m3, e))
    assert d3 > 10


def test_exceedance_and_score_order():
    rng = np.random.default_rng(0)
    rows = [dict(base2=float(x), dip_ev=float(y), burst_ev=float(zz)) for x, y, zz in rng.normal(size=(5000, 3))]
    tails = c8.tail_table(rows)
    for c in c8.COMPONENTS:
        assert abs(c8.exceed(0.0, tails[c]) - 0.5) < 0.03
        assert c8.exceed(1e9, tails[c]) == 1.0 / 5001
        assert c8.exceed(-np.inf, tails[c]) == 1.0
        v = np.sort([r[c] for r in rows])
        assert c8.exceed(v[-10], tails[c]) == 10 / 5000      # exact in the tail
        xs = np.linspace(-3, 4, 50)
        assert np.all(np.diff([c8.exceed(x, tails[c]) for x in xs]) <= 1e-12)


def test_ch8_v3_fpr_near_target_on_synthetic_constants():
    rows = [c8.stats(*ztf_like(seed=s)) for s in range(400)]
    table = c8.add_tails(c8.reference_table(pd.DataFrame(rows)), rows)
    thr = c8.threshold([c8.score(r, table) for r in rows], 0.05)
    fresh = [c8.stats(*ztf_like(seed=1000 + s)) for s in range(400)]
    rate = np.mean([c8.score(r, table) >= thr for r in fresh])
    assert rate < 0.12


def test_inject_records_nights():
    t = np.array([0.2, 0.3, 1.2, 5.2, 9.2, 30.1]); m = np.full(6, 15.0)
    assert c8.nights_covered(t, 0.0, 2.0) == 2 and c8.nights_covered(t, 4.0, 10.0) == 2
    assert c8.nights_covered(t, 0.0, 2.0, np.array([np.nan, np.nan, 15, 15, 15, 15])) == 1
    t, m, e = ztf_like(seed=3)
    for k in c8.KINDS:
        _, p = c8.inject(t, m, np.random.default_rng(1), k)
        assert 0 <= p["nights_in"] <= len(np.unique(np.floor(t)))
    _, p = c8.inject(t, m, np.random.default_rng(1), "trend")
    assert p["nights_in"] == len(np.unique(np.floor(t)))


def test_exceed_monotone_across_tail_junction():
    for n in (201, 1001, 3333):
        v = np.random.default_rng(n).normal(size=n)
        tails = c8.tail_table([dict(base2=x, dip_ev=x, burst_ev=x) for x in v])
        xs = np.sort(np.concatenate([v, np.linspace(-4, 4, 400)]))
        ex = [c8.exceed(x, tails["base2"]) for x in xs]
        assert np.all(np.diff(ex) <= 1e-12)


def test_tiles_v3_and_1b_v2_fresh():
    import pilot, ch01b
    man = dict(search=[dict(id=i, rows=2e5, dec=10.0, b=40.0) for i in range(120)])
    d3, s3 = pilot.tiles_v3(man); b2 = ch01b.tiles_1b_v2(man)
    old = ({t["id"] for part in pilot_tiles(man) for t in part} | {t["id"] for t in ch01b.tiles_1b(man)}
           | {t["id"] for part in pilot.tiles_v2(man) for t in part})
    ids3 = {t["id"] for t in d3 + s3}; ids1b = {t["id"] for t in b2}
    assert len(ids3) == 6 and len(ids1b) == 4 and not ids3 & old and not ids1b & old
    assert not ids3 & ids1b


def test_ch1b_known_diagnostics():
    import ch01b
    K = pd.DataFrame(dict(tile=[1] * 5, source_id=range(5), cls=["ECL", "ECL", "RR", "RS", "RS"],
                          med_mag=[15.0] * 5, amp_ztf=[0.02, 0.3, 0.6, 0.04, 0.08], n_epochs=[300] * 5,
                          stage=["cheap", "hit", "hit", "score", "not_processed"]))
    d = ch01b.known_diagnostics(K)
    assert d["n"] == 5 and d["by_stage"] == dict(cheap=1, score=1, hit=2, not_processed=1)
    assert d["by_class"]["ECL"]["recovered"] == 0.5
    assert d["by_class"]["RS"]["recovered"] == 0.0          # the not_processed survivor is not a miss
    assert d["by_amp_ztf"][0]["n"] == 2 and d["by_amp_ztf"][0]["recovered"] == 0.0
    # rate()-style: 200 cheap rejects, 800 survivors of which 400 processed with 300 hits -> 0.8 x 0.75 = 0.6
    K2 = pd.DataFrame(dict(cls=["X"] * 1000, amp_ztf=[0.3] * 1000,
                           stage=["cheap"] * 200 + ["hit"] * 300 + ["score"] * 100 + ["not_processed"] * 400))
    assert abs(ch01b._kd_rate(K2) - 0.6) < 1e-12
