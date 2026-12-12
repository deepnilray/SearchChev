import numpy as np, pandas as pd
from common import mask_of, source_arrays, stats, inject_line, normalise, region_range, WINDOWS, NS

def fake(nt=60, seed=0, shift=False):
    r = np.random.default_rng(seed)
    base = np.r_[np.linspace(50, 200, NS), np.linspace(300, 100, NS)]
    rows = []
    for i in range(nt):
        sc = r.uniform(0.9, 1.1)                       # brightness changes must not count as spectral change
        e = np.sqrt(base * sc)
        f = base * sc + r.normal(0, 1, 2 * NS) * e
        u0 = 3.695 + (r.uniform(-0.3, 0.3) if shift else 0)
        rows.append(dict(source_id=1, bp_obs_time=float(i), bp_pseudo_wavelength=u0 + 0.984 * np.arange(NS),
                         bp_flux=f[:NS], bp_flux_error=e[:NS], bp_masked_samples=[],
                         rp_pseudo_wavelength=-2.511 + 0.984 * np.arange(NS), rp_flux=f[NS:], rp_flux_error=e[NS:],
                         rp_masked_samples=[]))
    return pd.DataFrame(rows)

def test_mask_forms():
    assert mask_of([1, 3]).sum() == 2 and mask_of([1, 3])[3]
    a = np.zeros(NS, int); a[5] = 1
    assert mask_of(a).sum() == 1 and mask_of(a)[5]
    assert mask_of(None).sum() == 0 and mask_of([]).sum() == 0

def test_noise_ratio_near_one():
    st = stats(*source_arrays(fake()))
    assert 0.7 < np.nanmedian(st["R"]) < 1.3
    assert st["n_transits"] == 60

def test_brightness_scaling_removed():
    t, F, E, M = source_arrays(fake())
    s, _ = normalise(F * 3, E * 3, M)
    s0, _ = normalise(F, E, M)
    assert np.allclose(s, s0, equal_nan=True)

def test_regrid_keeps_noise_level():
    st = stats(*source_arrays(fake(shift=True)))
    assert np.nanmedian(st["R"]) < 1.6

def test_injected_line_detected_at_its_window():
    t, F, E, M = source_arrays(fake())
    st0 = stats(t, F, E, M)
    F2, E2 = inject_line(t, F, E, M, NS + 10, 3.0, rng=np.random.default_rng(1))
    st1 = stats(t, F2, E2, M)
    w = [i for i, (a, b) in enumerate(WINDOWS) if a <= NS + 10 < b]
    assert max(st1["R"][w]) > 3 * max(st0["R"][w])
    far = [i for i, (a, b) in enumerate(WINDOWS) if b <= 20]
    assert np.nanmax(np.abs(st1["R"][far] - st0["R"][far])) < 0.5

def test_too_few_transits():
    assert stats(*source_arrays(fake(nt=10))) is None

def test_region_range_nests():
    a, b = region_range("./data/region=5/sector_0/x.parquet")
    c, d = region_range("./data/region=5123/sector_0/x.parquet")
    assert a <= c < d <= b and b < 2 ** 63

def test_mask_all_ones_and_flags():
    assert mask_of(np.ones(NS)).sum() == NS
    assert mask_of([0] * 59 + [4]).sum() == 1 and mask_of([0] * 59 + [4])[59]
    assert mask_of(np.arange(NS)).sum() == NS

def test_occasional_masked_sample_does_not_raise_noise():
    d = fake()
    for i in range(0, 60, 7):                              # mask the brightest RP sample in a few transits
        d.at[i, "rp_masked_samples"] = [0]
    st0 = stats(*source_arrays(fake())); st1 = stats(*source_arrays(d))
    assert np.nanmedian(st1["R"]) < 1.2 * np.nanmedian(st0["R"]) and st1["flux_R"] < 1.3 * st0["flux_R"] + 0.2
