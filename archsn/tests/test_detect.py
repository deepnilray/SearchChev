import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import archsn as A

def lc(n=120, span=1900, seed=1, noise=0.02):
    r = np.random.default_rng(seed)
    t = np.sort(r.uniform(0, span, n)); m = 18.0 + r.normal(0, noise, n); e = np.full(n, noise)
    return t, m, e, r

def test_constant_not_detected():
    t, m, e, _ = lc()
    assert A.detect(t, m, e) is None

def test_supernova_on_host_detected():
    t, m, e, r = lc(seed=2)
    t0 = t[60]
    f = 10 ** (-0.4 * m) * (1 + 3.0 * A.sn_shape(t - t0))
    d = A.detect(t, -2.5 * np.log10(f), e)
    assert d is not None and d["kind"] == "flare" and abs(d["t_peak"] - t0) < 60

def test_periodic_variable_rejected():
    t, m, e, _ = lc(seed=3)
    m = m + 0.6 * np.sin(2 * np.pi * t / 37.3)
    assert A.detect(t, m, e) is None

def test_single_day_spike_rejected():
    t, m, e, _ = lc(seed=4)
    t = np.sort(np.r_[t, 500.0, 500.07, 500.15]); m = np.r_[m, 18.0, 18.0, 18.0]; e = np.full(len(t), 0.02)
    i = np.searchsorted(t, 500.0); m[i:i + 3] = 16.5
    assert A.detect(t, m, e) is None

def test_orphan_fading_detected():
    t = np.array([0, 0.1, 20, 20.1, 45, 45.1, 70, 70.1, 100.0])
    m = 17.5 + 0.02 * t + np.array([0, 0.01, 0, -0.01, 0, 0.01, 0, 0, 0])
    e = np.full(len(t), 0.03)
    d = A.detect(t, m, e)
    assert d is not None and d["kind"] == "orphan"

def test_orphan_constant_rejected():
    t = np.array([0, 0.1, 20, 20.1, 45, 45.1, 70, 70.1, 100.0]); m = np.full(len(t), 19.0); e = np.full(len(t), 0.03)
    assert A.detect(t, m, e) is None

def test_shuffled_flare_mostly_rejected():
    t, m, e, r = lc(seed=5)
    f = 10 ** (-0.4 * m) * (1 + 3.0 * A.sn_shape(t - t[60]))
    mm = -2.5 * np.log10(f)
    hits = sum(A.detect(t, r.permutation(mm), e) is not None for _ in range(50))
    assert hits <= 5

def test_injection_recovers_bright():
    t, m, e, r = lc(seed=6)
    rec = 0; tot = 0
    for _ in range(40):
        mi, dpk, t0, cov = A.inject(t, m, e, r)
        if dpk >= 1.0 and cov >= 3:
            tot += 1; d = A.detect(t, mi, e); rec += d is not None and abs(d["t_peak"] - t0) < 60
    assert tot == 0 or rec / tot >= 0.5
