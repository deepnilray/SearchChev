import os, sys
import numpy as np, pandas as pd, pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import plane as PL


def lc(n=400, P=None, amp=0.0, seed=0, sig=0.02, span=1500.0):
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(0, span, n))
    m = 16.0 + rng.normal(0, sig, n)
    if P:
        m = m + amp * np.sin(2 * np.pi * t / P)
    return t, m, np.full(n, sig)


def test_gaia_to_ztf_colour_terms():
    r, g = PL.gaia_to_ztf(np.array([15.0, 15.0, 15.0]), np.array([1.0, 2.0, np.nan]))
    assert abs((15.0 - r[0]) - 0.0405) < 1e-3            # G - r at BP-RP = 1
    assert g[1] - r[1] > g[0] - r[0] > 0                    # redder star: larger g - r
    assert r[2] == r[0]                                     # missing colour -> BP-RP 1


def test_flux_shares_and_needed_share():
    s = PL.flux_shares(15.0, np.array([15.0, 20.0]), np.array([0.0, 0.0]))
    assert abs(s[0] - 1 / (2 + 0.01)) < 1e-9 and abs(s[1] - 0.01 / 2.01) < 1e-9
    far = PL.flux_shares(15.0, np.array([15.0]), np.array([5.0]))
    assert far[0] < 0.05                                    # 5" away: little light inside a 2.5" PSF
    need, A = PL.needed_share(0.1)                          # fitted semi-amplitude 10% of the flux
    assert abs(A - 0.2) < 1e-12 and abs(need - 0.18) < 1e-12
    assert PL.needed_share(np.nan)[0] == 0.0 and PL.needed_share(0.8)[1] == 1.0


def test_colour_clip_and_red_extrapolation():
    r, g = PL.gaia_to_ztf(np.array([15.0, 15.0, 15.0]), np.array([2.75, 3.75, 6.0]))
    assert g[0] == g[1] == g[2]                             # g held at the fit edge
    assert abs((r[0] - r[1]) - 0.5) < 1e-12                 # r brighter by 0.5 mag per extra mag of BP-RP


def test_neighbours_ra_wrap():
    a = 1.0 / 3600
    T = pd.Series(dict(source_id=1, ra=0.0 + 0.2 * a, dec=0.0, G=16.0, bp_rp=1.0))
    F = _field([(1, 0.0 + 0.2 * a, 0.0, 16.0, 1.0, ""), (2, 360.0 - 0.8 * a, 0.0, 15.0, 1.0, "")])
    nb = PL.neighbours(T, F)
    assert list(nb.source_id) == [2] and abs(nb.sep.iloc[0] - 1.0) < 1e-6


def test_could_detect():
    t, m, e = lc(n=400, sig=0.02)
    assert PL.could_detect((t, m, e), 0.05) and not PL.could_detect((t, m, e), 0.002)
    t, m, e = lc(n=20, sig=0.5)
    assert not PL.could_detect((t, m, e), 0.05)


def test_interior():
    pytest.importorskip("astropy_healpix")
    from astropy_healpix import HEALPix
    import astropy.units as u
    hp = HEALPix(nside=2 ** 7, order="nested")
    lon, lat = hp.healpix_to_lonlat([1000])
    ra, dec = lon.to_value(u.deg)[0], lat.to_value(u.deg)[0]
    ok = PL.interior(np.array([ra, ra + 5.0]), np.array([dec, dec]), 7, 1000)
    assert ok[0] and not ok[1]
    bl = hp.boundaries_lonlat([1000], step=1)                # a corner of the pixel is on the edge
    assert not PL.interior(bl[0].to_value(u.deg)[0][:1], bl[1].to_value(u.deg)[0][:1], 7, 1000)[0]


def test_period_match():
    assert PL.period_match(2.0, 2.01) and PL.period_match(1.0, 2.0) and PL.period_match(4.0, 2.0)
    assert not PL.period_match(3.0, 2.0) and not PL.period_match(np.nan, 2.0)


def test_shows_period():
    pytest.importorskip("astropy")
    t, m, e = lc(P=3.3, amp=0.1)
    sig, amp = PL.shows_period(t, m, e, 3.3)
    assert sig and 0.06 < amp < 0.13
    assert PL.shows_period(t, m, e, 6.6)[0]                 # half of the given period is tested too
    sig0, _ = PL.shows_period(*lc(seed=4), 3.3)
    assert not sig0


def _field(rows):
    return pd.DataFrame(rows, columns=["source_id", "ra", "dec", "G", "bp_rp", "flag"])


def test_contamination_verdicts():
    pytest.importorskip("astropy")
    T = pd.Series(dict(source_id=1, ra=100.0, dec=0.0, G=16.0, bp_rp=1.0))
    tl = lc(P=2.5, amp=0.1, seed=1)
    a = 1.0 / 3600
    # bright neighbour 1" away (can explain) whose DR4 epoch light curve shows the period -> BLEND_DR4
    F = _field([(1, 100.0, 0.0, 16.0, 1.0, ""), (2, 100.0 + a, 0.0, 15.0, 1.0, "VARIABLE")])
    z = pd.DataFrame(dict(t=[tl[0]], m=[tl[1]], e=[tl[2]]))
    ep = {2: lc(P=2.5, amp=0.3, seed=2)}
    c = PL.contamination(T, tl, 2.5, F, {1: 0}, z, ep, {})
    assert c["verdict"] == "BLEND_DR4" and c["n_explain"] == 1
    # same neighbour, DR4 light curve flat -> cleared -> CLEAN
    c = PL.contamination(T, tl, 2.5, F, {1: 0}, z, {2: lc(seed=3)}, {})
    assert c["verdict"] == "CLEAN"
    # no DR4 light curve, no ZTF light curve of its own -> CONTAM_POSSIBLE; lookup error -> CONTAM_UNVERIFIED
    assert PL.contamination(T, tl, 2.5, F, {1: 0}, z, {2: None}, {})["verdict"] == "CONTAM_POSSIBLE"
    assert PL.contamination(T, tl, 2.5, F, {1: 0}, z, {}, {2: "down"})["verdict"] == "CONTAM_UNVERIFIED"
    # neighbour owns a ZTF light curve with a stronger signal at the period -> BLEND_ZTF
    nl = lc(P=2.5, amp=0.4, seed=5)
    z2 = pd.DataFrame(dict(t=[tl[0], nl[0]], m=[tl[1], nl[1] - 1.0], e=[tl[2], nl[2]]))
    assert PL.contamination(T, tl, 2.5, F, {1: 0, 2: 1}, z2, {2: None}, {})["verdict"] == "BLEND_ZTF"
    # neighbour owns a ZTF light curve, flat -> cleared
    fl = lc(seed=6)
    z3 = pd.DataFrame(dict(t=[tl[0], fl[0]], m=[tl[1], fl[1] - 1.0], e=[tl[2], fl[2]]))
    assert PL.contamination(T, tl, 2.5, F, {1: 0, 2: 1}, z3, {2: None}, {})["verdict"] == "CLEAN"
    # DR4 light curve too noisy to show the needed amplitude -> not cleared
    assert PL.contamination(T, tl, 2.5, F, {1: 0}, z, {2: lc(n=20, sig=0.5, seed=7)}, {})["verdict"] == "CONTAM_POSSIBLE"
    # DR4 light curve shows the period but far too weakly to explain the target -> CONTAM_POSSIBLE, not BLEND_DR4
    weak = lc(n=2000, P=2.5, amp=0.004, seed=8, sig=0.002)
    assert PL.contamination(T, tl, 2.5, F, {1: 0}, z, {2: weak}, {})["verdict"] == "CONTAM_POSSIBLE"
    # a faint neighbour cannot explain a 0.2 mag signal -> CLEAN without any lookup
    F2 = _field([(1, 100.0, 0.0, 16.0, 1.0, ""), (3, 100.0 + a, 0.0, 20.5, 1.0, "")])
    c = PL.contamination(T, tl, 2.5, F2, {1: 0}, z, {}, {})
    assert c["verdict"] == "CLEAN" and c["n_explain"] == 0 and c["n_neigh"] == 1


def test_assign_owners_brightest_in_psf():
    pytest.importorskip("astropy")
    a = 1.0 / 3600
    z = pd.DataFrame(dict(ra=[10.0, 10.0 + 10 * a], dec=[0.0, 0.0], n=[100, 100]))
    g = pd.DataFrame(dict(source_id=[1, 2, 3], ra=[10.0 + 0.3 * a, 10.0 - 0.8 * a, 10.0 + 10 * a], dec=[0, 0, 0.0],
                          G=[18.0, 15.0, 16.0], bp_rp=[1.0, 1.0, 1.0]))
    own = PL.assign_owners(z, g)
    assert own == {2: 0, 3: 1}                              # the brighter source takes the blended ZTF object


def test_target_and_constant_rows():
    g = pd.DataFrame(dict(source_id=[1, 2, 3, 4, 5], G=[14.0, 19.0, 15.0, 15.0, 15.0], ruwe=[1.0, 1.0, 2.0, 1.0, 1.0],
                          flag=["NON_VARIABLE", "", "", "VARIABLE", "POSSIBLE"]))
    own = {1: 0, 2: 1, 3: 2, 4: 3, 5: 4}
    assert list(PL.target_rows(g, own).source_id) == [1, 5]
    assert list(PL.constant_rows(g, own).source_id) == [1]
    assert list(PL.target_rows(g, {5: 0}).source_id) == [5]


def test_vsx_periodic():
    v = pd.DataFrame(dict(Type=["EA", "RRAB", "EW:", "CST", "SR", "UV", "ROT"], Period=[1.2, 0.5, 0.3, None, 80, None, 3.0]))
    assert list(PL.vsx_periodic(v).Type) == ["EA", "RRAB", "SR", "ROT"]


def test_pilot_tiles_seeded_and_in_range():
    tiles = [dict(id=f"6_{i}", order=6, npix=i, rows=1e5 if i % 3 else 1e7) for i in range(200)]
    a = PL.pilot_tiles(tiles); b = PL.pilot_tiles(tiles)
    assert [t["id"] for t in a] == [t["id"] for t in b] and len(a) == 20
    assert all(PL.ROWS_RANGE[0] <= t["rows"] <= PL.ROWS_RANGE[1] for t in a)


def test_gate_logic():
    sys.path.insert(0, os.path.dirname(HERE))
    import pilot as P
    row = lambda contam, period=1.0, true=1.0: dict(contam=contam, period=period, true_period=true)
    part = dict(tile=dict(id="6_1"), epoch_lookups=dict(asked=0, found=0, errors=0),
                const=dict(n=3000, n_cheap=300, rows=[row("CLEAN"), row("CONTAM_POSSIBLE"), row("BLEND_ZTF")]
                           + [row("NO_HIT")] * 197),
                vsx=dict(n=200, n_cheap=180, rows=[row("CLEAN", 2.0, 2.0)] * 120 + [row("CLEAN", 3.0, 2.0)] * 30
                         + [row("BLEND_DR4", 2.0, 2.0)] * 30),
                dr4known=dict(n=10, n_cheap=10, rows=[row("CLEAN")] * 5 + [row("NO_HIT")] * 5),
                targets=dict(n=5000, n_cheap=500, rows=[row("CLEAN")] * 3 + [row("CONTAM_POSSIBLE")] * 2),
                injections=[dict(inj_amp=0.1, inj_period=2.0, cheap=True, processed=True, hit=True, found_period=2.0,
                                 contam="CLEAN")] * 150 +
                           [dict(inj_amp=0.1, inj_period=2.0, cheap=True, processed=True, hit=False,
                                 found_period=np.nan, contam="NO_HIT")] * 100)
    r = P.gate([part])
    assert abs(r["fpr_constants"] - 0.1 * (2 / 200)) < 1e-12           # forwarded hits count; blends do not
    assert abs(r["fpr_constants_clean_only"] - 0.1 * (1 / 200)) < 1e-12
    assert r["constants_evaluated"] == 2700 + 200
    assert abs(r["vsx_rate_at_period"] - 0.9 * 120 / 180) < 1e-12
    assert abs(r["injection_gate_cell"]["rate"] - 0.6) < 1e-12
    assert r["checks"] == dict(fpr=True, injection=True, vsx=True) and r["verdict"] == "PASS"
    assert r["target_hit_verdicts"] == {"CLEAN": 3, "CONTAM_POSSIBLE": 2}
    assert r["vsx_hits_lost_to_contamination"] == {"BLEND_DR4": 30}
