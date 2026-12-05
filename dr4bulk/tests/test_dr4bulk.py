import os, sys
import numpy as np, pandas as pd, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import dr4bulk as d, events as ev

def sampling(n=80, span=1900, seed=0):
    r = np.random.default_rng(seed)
    return np.sort(2457000 + r.uniform(0, span, n) + 0)    # irregular, Gaia-like sparse sampling

def lc(P=0.37, amp=0.2, n=90, noise=0.01, seed=1, g=15.0):
    r = np.random.default_rng(seed); t = sampling(n, seed=seed)
    m = g + amp * np.sin(2 * np.pi * t / P + 1.0) + r.normal(0, noise, n)
    return t, m, np.full(n, noise)

def test_alias_flags():
    assert d.alias_flag(1.0) == "1d" and d.alias_flag(1.01) == "1d"
    assert d.alias_flag(4.0) != "" and d.alias_flag(1 / 365.25) == "1yr" and d.alias_flag(1 / 63.0) == "63d"
    assert d.alias_flag(2.0) == "1dx2"           # first harmonic of one day
    assert d.alias_flag(3.37) == "" and d.alias_flag(0.37) == ""

def test_region_range_nesting():
    lo, hi = d.region_range("data/region=000/sector_001/x.parquet")
    assert lo == 0 and hi - lo == (4 ** 10) << 35          # region 000 = level-2 cell
    # a child cell lies inside its parent
    a, b = d.region_range("data/region=A10222/s/x.parquet"); c, e = d.region_range("data/region=A1022/s/x.parquet")
    assert c <= a and b <= e

def test_periodogram_recovers_period_and_fap():
    t, m, e = lc(P=0.37)
    f, pw, fap = d.periodogram(t, m, e)
    assert abs(1 / f / 0.37 - 1) < 1e-3 and fap < 1e-10

def test_noise_gives_no_candidate():
    r = np.random.default_rng(5); t = sampling(); m = 15 + r.normal(0, 0.01, t.size); e = np.full(t.size, 0.01)
    out = d.analyse_source(t, m, e, do_events=False)
    assert "ls" not in out                       # prefilter rejects a flat star

def row(out):
    f, pw, fap, med, chi2, amp = out["ls"]
    return pd.DataFrame([dict(passed=True, period=1 / f, fap=fap, amp=amp, gmed=med)])

def test_verdict_accepts_real_signal():
    ok, alias = d.lc_cuts(row(d.analyse_source(*lc(P=0.37), do_events=False)))
    assert ok[0] and alias[0] == ""

def test_verdict_rejects_scanning_alias_and_faint_and_small_amp():
    ok, alias = d.lc_cuts(row(d.analyse_source(*lc(P=1.0), do_events=False)))      # 1 d
    assert not ok[0] and alias[0] == "1d"
    assert "ls" not in d.analyse_source(*lc(P=0.37, g=19.4, noise=0.01), do_events=False)   # outside G 12-19
    t, m, e = lc(P=0.37, amp=0.012, noise=0.002)
    out = d.analyse_source(t, m, e, do_events=False)
    assert "ls" not in out or not d.lc_cuts(row(out))[0][0]                           # amplitude below 0.05 mag

def test_close_neighbours():
    gs = pd.DataFrame({"ra": [10.0, 10.0 + 2 / 3600, 20.0], "dec": [-40.0, -40.0, -40.0], "phot_g_mean_mag": [15.0, 13.0, 16.0]})
    nb = d.close_neighbours(gs, 5.0)
    assert nb[0] == 13.0 and nb[1] == 15.0 and np.isnan(nb[2])

def ev_frame(t, m, e):
    f = ev.features({"G": (t, m, e)})
    f.update(source_id=1, parallax=5.0, parallax_error=0.1, pmra=10., pmdec=0., bp_rp=1.0, phot_g_mean_mag=15.0, gaia_class="STAR",
             flagged_variable=False, possible_variable=False, ruwe=1.0)
    return pd.DataFrame([f])

def test_event_dip_found_and_quiet_star_not():
    t = sampling(120, seed=3); r = np.random.default_rng(3); e = np.full(t.size, 0.01)
    m = 15 + r.normal(0, 0.01, t.size)
    sel = (t > t[60]) & (t < t[60] + 80); m[sel] += 0.6                              # 80 d, 0.6 mag dimming
    assert sel.sum() >= 5
    assert len(ev.search_dips(ev_frame(t, m, e))) + len(ev.search_impact(ev_frame(t, m, e))) >= 1
    m0 = 15 + r.normal(0, 0.01, t.size)
    assert len(ev.search_dips(ev_frame(t, m0, e))) == 0 and len(ev.search_step(ev_frame(t, m0, e))) == 0

def test_event_step_found():
    t = sampling(120, seed=4); r = np.random.default_rng(4); e = np.full(t.size, 0.01)
    m = 15 + r.normal(0, 0.01, t.size) + 0.5 * (t > t[60])
    assert len(ev.search_step(ev_frame(t, m, e))) == 1
