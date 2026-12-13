import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import ch1b_compare as C


def _stars(n, set_, amp_lo, amp_hi, p_rec, seed):
    rng = np.random.default_rng(seed)
    amp = rng.uniform(amp_lo, amp_hi, n)
    rec = rng.random(n) < p_rec(amp)
    return pd.DataFrame(dict(set=set_, amp_ztf=amp, period=rng.uniform(0.2, 30, n), G=rng.uniform(13, 18.5, n),
                             n_epochs=rng.integers(50, 900, n), stage=np.where(rec, "hit", "score"), cls="ECL",
                             tile=rng.integers(0, 4, n) + (100 if set_ == "1b" else 0)))


def _p(amp):
    return np.clip(amp * 3, 0, 0.95)          # recovery rises with amplitude


def test_same_per_bin_recovery_but_fainter_population_matches():
    ch1 = _stars(3000, "ch1", 0.01, 0.6, _p, 101)
    b = _stars(800, "1b", 0.01, 0.15, _p, 201)          # lower amplitudes, same per-amplitude recovery
    rep, bins = C.compare(pd.concat([ch1, b], ignore_index=True), n_boot=200)
    assert rep["raw_recovery_1b"] < rep["raw_recovery_ch1"] - 0.2
    assert rep["verdict"] == "MATCH", rep["standardised"]
    assert set(bins.dimension) == {"amp_ztf", "period", "G", "n_epochs"}


def test_lower_per_bin_recovery_is_lower():
    ch1 = _stars(1500, "ch1", 0.01, 0.6, _p, 3)
    b = _stars(1500, "1b", 0.01, 0.6, lambda a: 0.5 * _p(a), 4)
    rep, _ = C.compare(pd.concat([ch1, b], ignore_index=True), n_boot=200)
    assert rep["verdict"] == "LOWER" and rep["standardised"]["D"] < -0.1


def test_too_few_stars_is_inconclusive():
    ch1 = _stars(40, "ch1", 0.01, 0.6, _p, 5)
    b = _stars(40, "1b", 0.01, 0.6, _p, 6)
    rep, _ = C.compare(pd.concat([ch1, b], ignore_index=True), n_boot=300)
    assert rep["verdict"] == "INCONCLUSIVE"


def test_covariates_drop_undefined():
    d = pd.DataFrame(dict(amp_ztf=[0.07, np.nan, 0.1], period=[2.0, 2.0, -1.0], G=[15.0, 15.0, 15.0],
                          n_epochs=[400, 400, 400]))
    kept, X = C.covariates(d)
    assert len(kept) == 1 and X.shape == (1, 4)


def test_better_1b_is_match_and_drop_loss_is_lower():
    ch1 = _stars(3000, "ch1", 0.01, 0.6, _p, 7)
    b = _stars(800, "1b", 0.01, 0.6, lambda a: np.clip(_p(a) + 0.2, 0, 1), 8)
    rep, _ = C.compare(pd.concat([ch1, b], ignore_index=True), n_boot=200)
    assert rep["standardised"]["ci95"][0] > 0 and rep["verdict"] == "MATCH"
    b2 = _stars(800, "1b", 0.01, 0.6, _p, 9)
    b2.loc[b2.index[:200], ["period"]] = np.nan; b2.loc[b2.index[:200], "stage"] = "features"   # 25% dropped
    rep2, _ = C.compare(pd.concat([ch1, b2], ignore_index=True), n_boot=200)
    assert rep2["dropped_loss"] and rep2["verdict"] == "LOWER"


def test_nan_to_none():
    assert C.nan_to_none({"a": [np.nan, 1.0, np.int64(3)], "b": np.inf}) == {"a": [None, 1.0, 3], "b": None}
