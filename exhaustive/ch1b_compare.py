"""Channel 1 vs channel 1b: known-variable recovery in matched bins (Deepnil, 13 Dec 2026).

The question: is 1b's lower known-variable recovery (39% in the version-1 pilot) explained by the kind of known star in
its tiles (amplitude, period, brightness, number of epochs), or does the pipeline lose stars there that it keeps in
channel 1's tiles? Both sets are measured here with one code path, so only the tiles differ:

  - known stars = common.known(d) restricted to realsky.ZTF_VISIBLE classes (the 1b pilot's definition), after
    common.load_tile (3" isolation, G 13-18.5, ZTF r light curve);
  - recovery = the full frozen channel 1 decision: cheap cut, classifier score, shape, lunar windows (deviation 2),
    temporal consistency (realsky.ch1_stage). No cap: every known star in every tile is run;
  - channel 1 set: its 4 validation tiles (results/realsky1/model/manifest.json); 1b set: the 4 version-1 and 4
    version-2 pilot tiles (exhaustive/ch01b.py).

The channel 1 figure here is therefore re-measured under the whole decision, not the 0.84 validation recall (which
scored the classifier and shape test only).

Decision rule, fixed before any of these tables is computed (also in DECISIONS.md):
  primary: model-based standardisation. A logistic model of recovery is fitted to channel 1's known stars on
  log10 ZTF amplitude (5-95% range; cubic spline, 7 knots), log10 Lomb-Scargle period (cubic spline, 4 knots), G and
  log10 epochs; expected 1b recovery = mean of the model's prediction over 1b's known stars; D = observed 1b recovery
  minus expected. 95% interval by a two-stage bootstrap (2000 draws: tiles resampled within each set, then stars within
  each drawn tile; model refitted each time), because epochs, cadence and crowding vary by tile. Coarse cells were
  dropped before any data: inside a cell the two sets' amplitudes can differ enough to fake a deficit.
  MATCH: the interval's lower end is above -0.15 and its upper end is at or above 0 (1b no worse than channel 1).
  LOWER: the interval lies below 0. INCONCLUSIVE otherwise, treated as LOWER (look for the loss) until more stars
  settle it. Stars without covariates (featurizing failed, zero amplitude) cannot enter the model and always count as
  missed; if 1b's dropped fraction exceeds channel 1's by more than 0.05, that counts as a loss (LOWER) whatever D says.
  Also reported: raw recovery per tile, D with each tile left out, and a check that the 4 version-1 pilot tiles
  reproduce that pilot's 72 recovered of 184 known stars (a mismatch means the two code paths differ).
  secondary (reported, not decisive): logistic regression of recovery on log amplitude, log period, G, log epochs and
  a 1b indicator; the indicator's coefficient and its 95% interval (star-level, so its interval is too narrow).

    python exhaustive/ch1b_compare.py tiles   --out O                    # O/compare_tiles.json, one entry per job
    python exhaustive/ch1b_compare.py stars   --index K --out O ...      # O/stars_K.csv
    python exhaustive/ch1b_compare.py compare --parts DIR --out O        # O/compare_report.json, O/compare_bins.csv
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
for p in (HERE, ROOT):
    if p not in sys.path:
        sys.path.insert(0, p)

MODEL = os.path.join(ROOT, "results", "realsky1", "model")
# bins for the per-bin table (one dimension at a time)
N_KNOTS_AMP = 7
TABLE_BINS = dict(amp_ztf=[0.0, 0.03, 0.05, 0.1, 0.3, np.inf], period=[0.0, 0.3, 1.0, 10.0, 100.0, np.inf],
                  G=[13.0, 15.0, 16.5, 17.5, 18.6], n_epochs=[0, 100, 300, 600, np.inf])
N_BOOT = 2000
MATCH_FLOOR = -0.15
DROP_TOL = 0.05
V1_CHECK = (72, 184)
SEED = 20261216


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def tile_list():
    import ch01b as B
    man = json.load(open(os.path.join(MODEL, "manifest.json")))
    out = [dict(set="ch1", tile=t) for t in man["validation"]]
    out += [dict(set="1b", tile=t) for t in B.tiles_1b(man)] + [dict(set="1b", tile=t) for t in B.tiles_1b_v2(man)]
    return out


def _star(args):
    """Full channel 1 decision on one known star, with its covariates. Runs in a worker with ch01b._P loaded."""
    import realsky as R, ch01b as B
    t, m, e, cut = args
    rec = dict(amp_ztf=B.ztf_amp(m), n_epochs=int(len(t)), cheap=float(R.cheap_stats(t, m, e)))
    f = R._feat((t, m, e))
    rec["period"] = float(f["period"]) if f else np.nan
    if not (rec["cheap"] >= cut):                  # NaN counts as a cheap-cut miss, as in the pilot
        rec["stage"] = "cheap"
        return rec
    try:
        rec["stage"] = R.ch1_stage(f, t, m, e, B._P["clf"], B._P["thr"])[0]
    except Exception as ex:
        rec["stage"] = "error"; rec["error"] = str(ex)[:200]
    return rec


def run_stars(a):
    import realsky as R, ch01b as B
    from common import load_tile, known
    from multiprocessing import Pool
    job = json.load(open(os.path.join(a.out, "compare_tiles.json")))[a.index]
    tile = job["tile"]
    fz = B.load_frozen()
    with Pool(a.workers, initializer=B._init, initargs=(B.MODEL,)) as pool:   # forked before any I/O threads, as the pilot
        d = load_tile(tile, a.cache, a.scratch)
        kn = known(d, R.ZTF_VISIBLE)
        log(f"{job['set']} tile {tile['id']}: {len(d)} stars, {len(kn)} known")
        jobs = [(t, m, e, fz["cut"]) for t, m, e in zip(kn.t.values, kn.m.values, kn.e.values)]
        recs = pool.map(_star, jobs, chunksize=4)
    out = pd.DataFrame(recs).assign(set=job["set"], tile=tile["id"], source_id=kn.source_id.values,
                                    cls=kn.best_class_name.astype(str).values, G=kn.phot_g_mean_mag.values)
    out.to_csv(os.path.join(a.out, f"stars_{a.index:02d}.csv"), index=False)
    log("stages:", out.stage.value_counts().to_dict())


# ------------------------------------------------------------------------------------------------ analysis ---
def covariates(df):
    """log10 amplitude, log10 period, G, log10 epochs; rows with any undefined or non-positive value are dropped."""
    d = df[(df.amp_ztf > 0) & (df.period > 0) & (df.n_epochs > 0) & df.G.notna()]
    X = np.c_[np.log10(d.amp_ztf), np.log10(d.period), d.G, np.log10(d.n_epochs)]
    return d, X


def standardised(c1, cb, X1=None, Xb=None):
    """(observed 1b recovery, expected from a model fitted on channel 1, D, n 1b stars used).
    c1, cb: frames with column rec, already filtered by covariates(); X1, Xb their covariate arrays.
    Model: logistic regression on a cubic spline in log amplitude (knots at channel 1 quantiles) and in log period,
    plus G and log epochs linearly."""
    from sklearn.compose import ColumnTransformer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import SplineTransformer, StandardScaler
    y = c1.rec.to_numpy()
    if len(c1) < 30 or len(cb) == 0 or y.min() == y.max():
        return np.nan, np.nan, np.nan, 0
    ct = ColumnTransformer([("amp", SplineTransformer(n_knots=N_KNOTS_AMP, knots="quantile", extrapolation="linear"), [0]),
                            ("per", SplineTransformer(n_knots=4, knots="quantile", extrapolation="linear"), [1]),
                            ("lin", StandardScaler(), [2, 3])])
    m = make_pipeline(ct, LogisticRegression(C=10.0, max_iter=5000)).fit(X1, y)
    exp = float(m.predict_proba(Xb)[:, 1].mean())
    obs = float(cb.rec.mean())
    return obs, exp, obs - exp, int(len(cb))


def verdict(lo, hi):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "INCONCLUSIVE"
    if hi < 0:
        return "LOWER"
    if lo > MATCH_FLOOR and hi >= 0:
        return "MATCH"
    return "INCONCLUSIVE"


def fisher_p(k1, n1, k2, n2):
    from scipy.stats import fisher_exact
    if min(n1, n2) == 0:
        return np.nan
    return float(fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1])


def logistic(df):
    """Secondary: coefficient of the 1b indicator with covariates; (coef, lo95, hi95) or NaNs."""
    try:
        import statsmodels.api as sm
    except ImportError:
        return dict(coef=None, lo95=None, hi95=None, note="statsmodels not installed")
    d = df.dropna(subset=["amp_ztf", "period", "G", "n_epochs"])
    d = d[(d.amp_ztf > 0) & (d.period > 0) & (d.n_epochs > 0)]
    X = pd.DataFrame(dict(lamp=np.log10(d.amp_ztf), lper=np.log10(d.period), G=d.G, ln=np.log10(d.n_epochs),
                          is1b=(d.set == "1b").astype(float)))
    X = sm.add_constant(X)
    try:
        r = sm.Logit(d.rec.astype(float), X).fit(disp=0)
        ci = r.conf_int().loc["is1b"]
        return dict(coef=float(r.params["is1b"]), lo95=float(ci[0]), hi95=float(ci[1]), n=int(len(d)))
    except Exception as ex:
        return dict(coef=None, lo95=None, hi95=None, note=str(ex)[:200])


def compare(df, seed=SEED, n_boot=N_BOOT):
    df = df.copy()
    df["rec"] = (df.stage == "hit").astype(int)
    c1, X1 = covariates(df[df.set == "ch1"]); cb, Xb = covariates(df[df.set == "1b"])
    obs, exp, D, n_used = standardised(c1, cb, X1, Xb)
    rng = np.random.default_rng(seed); boots = []

    def draw(c, X):
        """Two-stage resample: tiles with replacement, then stars within each drawn tile."""
        tiles = c.tile.to_numpy(); ut = np.unique(tiles); idx = []
        for tt in rng.choice(ut, len(ut), replace=True):
            w = np.flatnonzero(tiles == tt)
            idx.append(rng.choice(w, len(w), replace=True))
        idx = np.concatenate(idx)
        return c.iloc[idx], X[idx]
    for _ in range(n_boot):
        if len(c1) == 0 or len(cb) == 0:
            boots.append(np.nan); continue
        b1, bx1 = draw(c1, X1); bb, bxb = draw(cb, Xb)
        boots.append(standardised(b1, bb, bx1, bxb)[2])
    boots = np.array([x for x in boots if np.isfinite(x)])
    lo, hi = (np.percentile(boots, [2.5, 97.5]) if len(boots) > 0.9 * n_boot else (np.nan, np.nan))
    loo = {}
    for s_, c, X in (("ch1", c1, X1), ("1b", cb, Xb)):
        for tt in np.unique(c.tile):
            k = (c.tile != tt).to_numpy()
            loo[f"{s_}|{tt}"] = (standardised(c1[k], cb, X1[k], Xb)[2] if s_ == "ch1"
                                 else standardised(c1, cb[k], X1, Xb[k])[2])
    per_tile = {f"{s_}|{tt}": dict(n=int(len(g)), recovered=int(g.rec.sum()), rate=float(g.rec.mean()))
                for (s_, tt), g in df.groupby(["set", "tile"])}
    drop = {}
    for s_, c in (("ch1", c1), ("1b", cb)):
        allx = df[df.set == s_]; dd = allx[~allx.index.isin(c.index)]
        drop[s_] = dict(n_all=int(len(allx)), n_dropped=int(len(dd)),
                        frac=float(len(dd) / len(allx)) if len(allx) else None,
                        stages={k: int(x) for k, x in dd.stage.value_counts().items()})
    drop_loss = bool(drop["1b"]["frac"] is not None and drop["ch1"]["frac"] is not None
                     and drop["1b"]["frac"] - drop["ch1"]["frac"] > DROP_TOL)
    v = verdict(lo, hi)
    if v == "MATCH" and drop_loss:
        v = "LOWER"
    rows = []
    for col, edges in TABLE_BINS.items():
        b = pd.cut(df[col], edges, right=False)
        for iv in b.cat.categories:
            s1 = df[(df.set == "ch1") & (b == iv)]; sb = df[(df.set == "1b") & (b == iv)]
            k1, kb = int(s1.rec.sum()), int(sb.rec.sum())
            rows.append(dict(dimension=col, bin=str(iv), n_ch1=len(s1), rec_ch1=k1 / len(s1) if len(s1) else np.nan,
                             n_1b=len(sb), rec_1b=kb / len(sb) if len(sb) else np.nan,
                             fisher_p=fisher_p(k1, len(s1), kb, len(sb))))
    stages = {s: {k: int(v_) for k, v_ in g.stage.value_counts().items()} for s, g in df.groupby("set")}
    rep = dict(n_ch1=int((df.set == "ch1").sum()), n_1b=int((df.set == "1b").sum()),
               raw_recovery_ch1=float(df[df.set == "ch1"].rec.mean()) if (df.set == "ch1").any() else None,
               raw_recovery_1b=float(df[df.set == "1b"].rec.mean()) if (df.set == "1b").any() else None,
               standardised=dict(observed_1b=obs, expected_from_ch1=exp, D=D, ci95=[float(lo), float(hi)],
                                 n_1b_used=n_used, n_ch1_used=int(len(c1)), n_1b_all=int((df.set == "1b").sum()),
                                 model="logistic; cubic splines in log amplitude (7 knots) and log period (4 knots)",
                                 bootstrap="two-stage: tiles, then stars"),
               dropped=drop, dropped_loss=drop_loss, per_tile=per_tile, leave_one_tile_out_D=loo,
               verdict=v, match_floor=MATCH_FLOOR, logistic=logistic(df), stages=stages,
               stages_by_class={f"{s}|{c}": {k: int(x) for k, x in g.stage.value_counts().items()}
                                for (s, c), g in df.groupby(["set", "cls"])})
    return rep, pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["tiles", "stars", "compare", "posthoc"])
    ap.add_argument("--stars", default="compare_stars.csv")
    ap.add_argument("--out", default="out"); ap.add_argument("--parts", default="parts")
    ap.add_argument("--tiles", default="out/compare_tiles.json")
    ap.add_argument("--cache", default="cache"); ap.add_argument("--scratch", default="scratch")
    ap.add_argument("--index", type=int, default=0); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    for d in (a.out, a.cache, a.scratch):
        os.makedirs(d, exist_ok=True)
    if a.cmd == "tiles":
        tl = tile_list()
        json.dump(tl, open(os.path.join(a.out, "compare_tiles.json"), "w"), indent=1, default=float)
        print(json.dumps(list(range(len(tl)))))
    elif a.cmd == "stars":
        run_stars(a)
    elif a.cmd == "posthoc":
        posthoc(a)
    else:
        import glob
        tl = json.load(open(a.tiles))
        fs = sorted(glob.glob(os.path.join(a.parts, "stars_*.csv")))
        have = {int(os.path.basename(f)[6:8]) for f in fs}
        missing = [i for i in range(len(tl)) if i not in have]
        df = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
        rep, bins = compare(df)
        rep["n_parts"] = len(fs); rep["missing_jobs"] = missing
        v1 = [e["tile"]["id"] for e in tl if e["set"] == "1b"][:4]
        sub = df[(df.set == "1b") & df.tile.isin(v1)]
        rep["v1_check"] = dict(expected=list(V1_CHECK), got=[int((sub.stage == "hit").sum()), int(len(sub))],
                               ok=bool([int((sub.stage == "hit").sum()), int(len(sub))] == list(V1_CHECK)))
        if missing:
            rep["verdict"] = "INCOMPLETE"
        json.dump(nan_to_none(rep), open(os.path.join(a.out, "compare_report.json"), "w"), indent=1)
        bins.to_csv(os.path.join(a.out, "compare_bins.csv"), index=False)
        df.to_csv(os.path.join(a.out, "compare_stars.csv"), index=False)
        print(json.dumps(nan_to_none({k: rep[k] for k in ("verdict", "standardised", "raw_recovery_ch1",
                                                         "raw_recovery_1b", "v1_check")})))
        if missing:
            sys.exit(f"missing tile jobs {missing}: report written, verdict INCOMPLETE")


PERIODIC = ("ECL", "RR", "RS", "CEP", "T2CEP")


def posthoc(a):
    """POST-HOC (chosen after the pre-registered comparison came out INCONCLUSIVE): the same estimator and rule on
    subsets by DR4 class, plus recovery by class and by tile, to find where 1b loses known stars."""
    df = pd.read_csv(a.stars); df["rec"] = (df.stage == "hit").astype(int)
    out = dict(note="post-hoc; class subsets chosen after seeing the pre-registered result", subsets={})
    for name, keep in [("all", df.cls.notna() | True), ("no_YSO", df.cls != "YSO"), ("periodic", df.cls.isin(PERIODIC))]:
        rep, bins = compare(df[keep].reset_index(drop=True))
        out["subsets"][name] = {k: rep[k] for k in ("verdict", "standardised", "raw_recovery_ch1", "raw_recovery_1b",
                                                    "n_ch1", "n_1b")}
        bins.to_csv(os.path.join(a.out, f"posthoc_bins_{name}.csv"), index=False)
    g = lambda by: {f"{k[0]}|{k[1]}": dict(n=int(v["size"]), rec=float(v["mean"]))
                    for k, v in df.groupby(["set", by]).rec.agg(["size", "mean"]).iterrows()}
    out["by_class"] = g("cls")
    out["by_tile_periodic"] = {f"{k[0]}|{k[1]}": dict(n=int(v["size"]), rec=float(v["mean"])) for k, v in
                               df[df.cls.isin(PERIODIC)].groupby(["set", "tile"]).rec.agg(["size", "mean"]).iterrows()}
    out["stage_by_class"] = {f"{k[0]}|{k[1]}|{k[2]}": int(v) for k, v in df.groupby(["set", "cls", "stage"]).size().items()}
    json.dump(nan_to_none(out), open(os.path.join(a.out, "posthoc_report.json"), "w"), indent=1)
    print(json.dumps(nan_to_none(out["subsets"])))


def nan_to_none(x):
    """Strict JSON: NaN and infinities become null."""
    if isinstance(x, dict):
        return {k: nan_to_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [nan_to_none(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    return x


if __name__ == "__main__":
    main()
