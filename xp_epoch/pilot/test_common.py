import numpy as np, pandas as pd
from common import mask_of, source_arrays, stats, inject_line, normalise, region_range, trend_stat, WINDOWS, NS

def fake(nt=60, seed=0, shift=False, fov_effect=0.0):
    r = np.random.default_rng(seed)
    base = np.r_[np.linspace(50, 200, NS), np.linspace(300, 100, NS)]
    rows = []
    for i in range(nt):
        sc = r.uniform(0.9, 1.1)                       # brightness changes must not count as spectral change
        e = np.sqrt(base * sc)
        fov = i % 2
        shape = 1 + fov_effect * fov * np.r_[np.linspace(-1, 1, NS), np.linspace(-1, 1, NS)]   # instrument tilt
        f = base * sc * shape + r.normal(0, 1, 2 * NS) * e
        u0 = 3.695 + (r.uniform(-0.3, 0.3) if shift else 0)
        rows.append(dict(source_id=1, transit_id=(i << 17) | (fov << 15) | ((1 + i % 7) << 12) | 500,
                         bp_gate=4, rp_gate=4, bp_ac_window_centre=float(r.uniform(20, 1970)),
                         rp_ac_window_centre=float(r.uniform(20, 1970)), window_class=0, bp_obs_time=float(i), bp_pseudo_wavelength=u0 + 0.984 * np.arange(NS),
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
    t, F, E, M, C = source_arrays(fake())
    s, _ = normalise(F * 3, E * 3, M)
    s0, _ = normalise(F, E, M)
    assert np.allclose(s, s0, equal_nan=True)

def test_regrid_keeps_noise_level():
    st = stats(*source_arrays(fake(shift=True)))
    assert np.nanmedian(st["R"]) < 1.6

def test_injected_line_detected_at_its_window():
    t, F, E, M, C = source_arrays(fake())
    st0 = stats(t, F, E, M, C)
    F2, E2 = inject_line(t, F, E, M, NS + 10, 3.0, rng=np.random.default_rng(1))
    st1 = stats(t, F2, E2, M, C)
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


def test_field_of_view_shape_change_removed():
    st_plain = stats(*source_arrays(fake(fov_effect=0.3))[:4])          # no covariates: the tilt looks like variability
    st_model = stats(*source_arrays(fake(fov_effect=0.3)))               # with covariates: removed
    assert np.nanmedian(st_plain["R"]) > 1.5 * np.nanmedian(st_model["R"]) and np.nanmedian(st_model["R"]) < 1.3

def test_trend_stat_sees_step_not_noise():
    r = np.random.default_rng(3); t = np.arange(90.0)
    noise = [trend_stat(r.normal(0, 1, 90), t) for _ in range(200)]
    assert np.median(noise) < 6
    assert trend_stat(r.normal(0, 1, 90) + 2 * (t > 45), t) > 50

def test_injected_step_raises_trend():
    t, F, E, M, C = source_arrays(fake())
    F2, E2 = inject_line(t, F, E, M, NS + 10, 1.0, rng=np.random.default_rng(2))
    w = [i for i, (a, b) in enumerate(WINDOWS) if a <= NS + 10 < b]
    assert max(stats(t, F2, E2, M, C)["T"][w]) > 5 * max(stats(t, F, E, M, C)["T"][w])


def drift_star(seed, drift=0.2):
    """a constant star whose recorded shape drifts slowly with time (instrument response), times shared by all stars."""
    d = fake(seed=seed)
    for i in range(len(d)):
        tilt = 1 + drift * (i / len(d)) * np.r_[np.linspace(-1, 1, NS), np.linspace(-1, 1, NS)]
        d.at[i, "bp_flux"] = np.asarray(d.at[i, "bp_flux"]) * tilt[:NS]
        d.at[i, "rp_flux"] = np.asarray(d.at[i, "rp_flux"]) * tilt[NS:]
    return d

def test_scan_correction_removes_common_drift():
    from common import ref_residuals, scan_correction
    refs = [ref_residuals(source_arrays(drift_star(s))) for s in range(1, 9)]
    rt = np.concatenate([r[0] for r in refs]); rr = np.vstack([r[1] for r in refs])
    own = np.concatenate([np.full(len(r[0]), k) for k, r in enumerate(refs)]); col = np.zeros(len(rt))
    arr = source_arrays(drift_star(99))
    corr = scan_correction(arr[0], rt, rr, col, own, 0.0, -1)
    plain = stats(*arr); fixed = stats(*arr, corr=corr)
    assert np.nanmedian(plain["T"]) > 5 * np.nanmedian(fixed["T"]) and np.nanmedian(fixed["T"]) < 6

def test_scan_correction_keeps_own_change():
    from common import ref_residuals, scan_correction
    refs = [ref_residuals(source_arrays(fake(seed=s))) for s in range(1, 9)]
    rt = np.concatenate([r[0] for r in refs]); rr = np.vstack([r[1] for r in refs])
    own = np.concatenate([np.full(len(r[0]), k) for k, r in enumerate(refs)]); col = np.zeros(len(rt))
    t, F, E, M, C = source_arrays(fake(seed=50))
    F2, E2 = inject_line(t, F, E, M, NS + 10, 1.0, rng=np.random.default_rng(4))
    corr = scan_correction(t, rt, rr, col, own, 0.0, -1)
    w = [i for i, (a, b) in enumerate(WINDOWS) if a <= NS + 10 < b]
    assert max(stats(t, F2, E2, M, C, corr)["T"][w]) > 5 * max(stats(t, F, E, M, C, corr)["T"][w])

def test_scan_correction_needs_cover_per_sample():
    from common import scan_correction
    rr = np.zeros((6, 2 * NS)); rr[:3, 7] = np.nan            # sample 7 covered by only 3 of 6 references
    c = scan_correction(np.array([0.0]), np.zeros(6), rr, np.zeros(6), np.arange(6), 0.0, -1)
    assert np.isnan(c[0, 7]) and np.isfinite(c[0, 8])
