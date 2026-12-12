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
    assert d.alias_flag(1 / 1.0351) == "lunar" and d.alias_flag(1 / 29.53) == "lunar"   # deviation 2026-12-12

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


# ---- bulk-file boundaries: a star's rows can continue in the neighbouring files
def _fake_files(monkeypatch, files, south):
    """files: list of (name, DataFrame of source_id rows) in source_id order; south: names the survey processes."""
    data = {n: df for n, df in files}
    monkeypatch.setattr(d, "epoch_files", lambda: {"all": [n for n, _ in files], "idx": {n: i for i, (n, _) in enumerate(files)}, "south": set(south)})
    monkeypatch.setattr(d, "rows_of", lambda fn, sid: data[fn][data[fn].source_id == sid])
    return data

def _ep(ids, tag):
    return pd.DataFrame({"source_id": ids, "g_obs_time": np.arange(len(ids), dtype=float), "g_mag": 15.0,
                         "g_flux_over_error": 100.0, "tag": tag})

def test_boundary_extends_last_star_into_next_files(monkeypatch):
    data = _fake_files(monkeypatch, [("a", _ep([1, 1, 2, 5, 5], "a")), ("b", _ep([5, 5], "b")), ("c", _ep([5, 7], "c"))], {"a", "b", "c"})
    st = {}; out = d.complete_boundaries("a", data["a"], st)
    assert (out.source_id == 5).sum() == 5 and st["boundary_last"] == "extended" and st["boundary_rows_added"] == 3
    assert list(out.source_id) == sorted(out.source_id)

def test_boundary_drops_first_star_owned_by_earlier_processed_file(monkeypatch):
    data = _fake_files(monkeypatch, [("a", _ep([1, 5], "a")), ("b", _ep([5, 5, 8], "b"))], {"a", "b"})
    st = {}; out = d.complete_boundaries("b", data["b"], st)
    assert 5 not in set(out.source_id) and set(out.source_id) == {8} and st["boundary_first"].startswith("dropped")

def test_boundary_adds_earlier_rows_from_unprocessed_file(monkeypatch):
    data = _fake_files(monkeypatch, [("a", _ep([1, 5], "a")), ("b", _ep([5, 5, 8], "b"))], {"b"})     # a is north: not processed
    st = {}; out = d.complete_boundaries("b", data["b"], st)
    assert (out.source_id == 5).sum() == 3 and st["boundary_first"] == "extended" and st["boundary_rows_added"] == 1

def test_boundary_single_star_file_owned_earlier_is_empty(monkeypatch):
    data = _fake_files(monkeypatch, [("a", _ep([1, 5], "a")), ("b", _ep([5, 5], "b")), ("c", _ep([5, 9], "c"))], {"a", "b", "c"})
    st = {}; out = d.complete_boundaries("b", data["b"], st)
    assert len(out) == 0 and st["boundary_last"] == "none"

def test_boundary_each_star_counted_once_across_files(monkeypatch):
    files = [("a", _ep([1, 2, 2], "a")), ("b", _ep([2, 3, 3], "b")), ("c", _ep([3, 3], "c")), ("e", _ep([3, 4], "e"))]
    data = _fake_files(monkeypatch, files, {n for n, _ in files})
    outs = [d.complete_boundaries(n, data[n], {}) for n, _ in files]
    allrows = pd.concat(outs)
    total = pd.concat([df for _, df in files])
    assert allrows.source_id.value_counts().sort_index().equals(total.source_id.value_counts().sort_index())
    for s in (1, 2, 3, 4):
        assert sum(s in set(o.source_id) for o in outs) == 1      # analysed by exactly one file

def test_vsx_match_keeps_only_close_pairs():
    import vsxmatch
    A = pd.DataFrame({"source_id": [1, 2, 3], "ra": [10.0, 10.0, 200.0], "dec": [-40.0, -40.01, -60.0], "period": [0.5, 1.0, 2.0]})
    V = pd.DataFrame({"Name": ["V1", "V3"], "Type": ["EW", "RRAB"], "Period": [0.5, 2.0], "RAJ2000": [10.0 + 1.0 / 3600 / np.cos(np.radians(40)), 200.0],
                      "DEJ2000": [-40.0, -60.0 + 2.0 / 3600], "min": [15.5, 16.0], "max": [15.0, 15.2]})
    M = vsxmatch.match(A, V)
    assert list(M.source_id) == [1] and M.vsx_name.iloc[0] == "V1" and abs(M.vsx_amp.iloc[0] - 0.5) < 1e-9
    assert len(vsxmatch.match(A.iloc[:0], V)) == 0

def test_boundary_uses_files_of_the_current_phase(monkeypatch):
    data = _fake_files(monkeypatch, [("a", _ep([1, 5], "a")), ("b", _ep([5, 5, 8], "b"))], {"a", "b"})
    monkeypatch.setattr(d, "PROCESSED", {"b"})                  # validation sample holds b but not a
    st = {}; out = d.complete_boundaries("b", data["b"], st)
    assert (out.source_id == 5).sum() == 3 and st["boundary_first"] == "extended"


def test_frozen_md_lists_code_sha():
    import hashlib, re as _re
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    h = hashlib.sha256(b"".join(open(os.path.join(d, x), "rb").read() for x in ("dr4bulk.py", "events.py"))).hexdigest()[:16]
    listed = _re.findall(r"(?:frozen|deviation)_code_sha:\s*([0-9a-f]{16})", open(os.path.join(d, "FROZEN.md")).read())
    assert h in listed, "dr4bulk code changed after freezing: add a deviation_code_sha entry to FROZEN.md"


def test_frozen_md_constants_match_code():
    import re as _re
    txt = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "FROZEN.md")).read()
    for name in ["MIN_EPOCHS", "PREF_CHI2", "ERR_FLOOR", "AMP_MIN", "FMIN", "FMAX", "FAP_MAX", "GMIN", "GMAX", "RUWE_MAX"]:
        m = _re.search(rf"\b{name}\s*=\s*(\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", txt)
        assert m is not None, name
        assert float(m.group(1)) == float(getattr(d, name)), name
