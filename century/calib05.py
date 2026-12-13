"""Century-change rule for changes of about 0.5 mag: set on Phase 1 comparison stars of one fold, checked on the other.
The Phase 1 gate at 0.2 mag failed (summary.json of run 48967380885). This script keeps the Phase 1 systematics model
(model.build) unchanged and replaces only the decision rule, so the light curves of that run are reused as they are.

Rule (a star is flagged when all three hold):
 1. size: |zD| >= Z and |D - locD| >= DMIN, or |zS| >= Z and |S - locS| >= DMIN (S in mag per century);
 2. stable within each era: the robust scatter of the normalised residuals about the better of a straight line and a
    single break (two levels) over the whole span, in each era with at least MIN_ERA_PTS points, is at most the STAB_Q quantile of comparison stars of the other fold (same G bin when it
    holds >= 200 stars, else the whole fold);
 3. not aligned with the Menzel-gap break: rejected when the best single break year lies within BREAK_PAD yr of the gap
    [GAP_LO, GAP_HI] and the two-level model fits better than the straight line.
(Z, DMIN) is picked on the calibration fold (CAL_FOLD) from a fixed grid: among points whose false-alarm rate on that
fold's testable comparison stars is <= FA_CAL, the one with the highest minimum recovery at TARGET mag (G <= G_GATE,
linear and step, fades and brightenings), ties to the smaller Z then smaller DMIN. The validation fold then decides:
GO if its false-alarm rate is <= FA_GATE and its minimum recovery at TARGET is >= REC_GATE.
Known by design: rule 3 vetoes every change whose best break falls in [GAP_LO - BREAK_PAD, GAP_HI + BREAK_PAD], so injected
steps landing there (about a quarter of steps drawn from 1900-1985) count as misses and step recovery cannot rise far
above 0.6; and the rule is not built to catch single episodes (their recovery is reported but is not in the gate).
Usage: python calib05.py OUTDIR SHARD1.pkl.gz [...]"""
import os, json, argparse
import numpy as np
import pandas as pd
import model as M
from common import an, GAP_LO, GAP_HI

TARGET = 0.5
Z_GRID = (5.0, 6.0, 7.0, 8.0)
DMIN_GRID = (0.20, 0.25, 0.30)
STAB_Q = 0.995
BREAK_PAD = 2.0
BREAK_YEARS = np.arange(1895.0, 1985.5, 1.0)
MIN_SIDE = 10
FA_CAL, FA_GATE, REC_GATE, G_GATE = 0.001, 0.002, 0.5, 12.0
CAL_FOLD, VAL_FOLD = 0, 1
AMPS = (0.3, 0.5, 0.7, 1.0)
KINDS = ("linear", "step", "episode")
HOSTS_PER_FOLD = 2000


def era_scatter(t, u):
    """Largest robust scatter of normalised residuals u over the two eras (nan when neither era has MIN_ERA_PTS points)."""
    out = [1.4826 * np.median(np.abs(u[e] - np.median(u[e]))) for e in (t < GAP_LO, t >= GAP_HI) if e.sum() >= M.MIN_ERA_PTS]
    return float(max(out)) if out else np.nan


def best_break(t, r, sig):
    """Best single break year (two weighted levels), whether that model beats a weighted straight line over the whole
    span, and the normalised residuals about the better of the two models. t sorted."""
    w = 1 / sig ** 2
    cw, cwr, cwr2 = np.cumsum(w), np.cumsum(w * r), np.cumsum(w * r * r)
    Wt, Rt, R2t = cw[-1], cwr[-1], cwr2[-1]
    best_c, best_y = np.inf, np.nan
    for y in BREAK_YEARS:
        k = int(np.searchsorted(t, y))          # points [0, k) before the break
        if k < MIN_SIDE or len(t) - k < MIN_SIDE: continue
        wl, rl, r2l = cw[k - 1], cwr[k - 1], cwr2[k - 1]
        wr, rr, r2r = Wt - wl, Rt - rl, R2t - r2l
        c = (r2l - rl ** 2 / wl) + (r2r - rr ** 2 / wr)
        if c < best_c - 1e-9: best_c, best_y = c, float(y)
    tm = (w * t).sum() / Wt; x = t - tm; sxx = (w * x * x).sum()
    b = (w * x * r).sum() / sxx if sxx > 0 else 0.0
    a = Rt / Wt
    res_lin = r - a - b * x
    c_lin = float((w * res_lin ** 2).sum())
    step_better = bool(best_c < c_lin)
    if step_better:
        k = int(np.searchsorted(t, best_y))
        res = r - np.where(np.arange(len(t)) < k, cwr[k - 1] / cw[k - 1], (Rt - cwr[k - 1]) / (Wt - cw[k - 1]))
    else:
        res = res_lin
    return best_y, step_better, res / sig


def feats(t, r, sig):
    """D, sD, S, sS exactly as model.star_stats, plus the stability and break statistics. t sorted."""
    cl = M.clusters(t)
    e, l = t < GAP_LO, t >= GAP_HI
    me, se_e, _, _ = M.huber_mean(r[e], sig[e], cl[e])
    ml, se_l, _, _ = M.huber_mean(r[l], sig[l], cl[l])
    D, sD = (ml - me, float(np.hypot(se_e, se_l))) if np.isfinite(me) and np.isfinite(ml) else (np.nan, np.nan)
    S, sS, _ = an.weighted_trend(t, r, sig)
    yb, step_better, u = best_break(t, r, sig)
    gap_al = bool(np.isfinite(yb) and GAP_LO - BREAK_PAD <= yb <= GAP_HI + BREAK_PAD and step_better)
    return dict(D=D, sD=sD, S=S * 100, sS=sS * 100, stab=era_scatter(t, u), ybreak=yb, gap_aligned=gap_al)


def stab_thresholds(df):
    """Per fold f: STAB_Q quantile of era scatter among testable comparison stars of the other fold, per G bin."""
    thr = {}
    for f in (0, 1):
        n = df[(df.role == "comparison") & (df.fold != f) & df.testable]
        allq = float(np.nanquantile(n.stab, STAB_Q))
        for b in range(len(M.G_BINS) - 1):
            v = n[n.gb == b].stab.dropna()
            thr[(f, b)] = float(np.quantile(v, STAB_Q)) if len(v) >= 200 else allq
    return thr


def rule(zD, zS, devD, devS, stab, thr_stab, gap_al, Z, DMIN):
    big = ((np.abs(np.nan_to_num(zD)) >= Z) & (np.abs(np.nan_to_num(devD)) >= DMIN)) | \
          ((np.abs(np.nan_to_num(zS)) >= Z) & (np.abs(np.nan_to_num(devS)) >= DMIN))
    stable = np.nan_to_num(np.asarray(stab, float), nan=np.inf) <= np.asarray(thr_stab, float)
    return big & stable & ~np.asarray(gap_al, bool)


_J = {}


def _host(job):
    sid, seed = job
    rng = np.random.default_rng(int(seed)); h = _J["hosts"].loc[sid]; tabs = _J["tabs"]
    g = _J["lcs"][sid]; t = g.t.values; o = np.argsort(t); t = t[o]; r = g.r2.values[o]; sg = g.sig.values[o]
    base = dict(h); out = []
    for kind in KINDS:
        for A in AMPS:
            for sgn in (1, -1):
                s = feats(t, r + sgn * M.inject(t, kind, A, rng), sg)
                row = dict(base); row.update(s)
                z = M.z_scores(row, tabs)
                out.append(dict(sid=sid, fold=h.fold, G=h.G, gb=h.gb, kind=kind, A=A, sign=sgn, zD=z["zD"], zS=z["zS"],
                                devD=s["D"] - h.locD, devS=s["S"] - h.locS, stab=s["stab"], thr_stab=h.thr_stab,
                                gap_aligned=s["gap_aligned"]))
    return out


def flags(d, Z, DMIN):
    return rule(d.zD.values, d.zS.values, d.devD.values, d.devS.values, d.stab.values, d.thr_stab.values,
                d.gap_aligned.values, Z, DMIN)


def min_recovery(inj, Z, DMIN, fold, A=TARGET, gmin=-np.inf, gmax=G_GATE, kinds=("linear", "step")):
    s = inj[inj.fold.isin([fold] if np.isscalar(fold) else list(fold)) & (inj.G >= gmin) & (inj.G <= gmax) & (inj.A == A)
            & inj.kind.isin(list(kinds))]
    if not len(s): return np.nan, {}
    s = s.assign(det=flags(s, Z, DMIN))
    by = s.groupby(["kind", "sign"]).det.mean()
    return float(by.min()), {f"{k}_{'brighten' if sg < 0 else 'fade'}": float(v) for (k, sg), v in by.items()}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("shards", nargs="+")
    ap.add_argument("--hosts", type=int, default=HOSTS_PER_FOLD)
    ap.add_argument("--frozen", help="confirmation mode: 'Z,DMIN,GMIN,GMAX' from FROZEN.md; gate on linear kinds only")
    ap.add_argument("--exclude", nargs="*", default=[], help="shard files whose stars are removed (Phase 1 stars)")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    B = M.build(a.shards, exclude=M.excluded_ids(a.exclude) if a.exclude else None)
    df, lcs, tabs = B["df"], B["lcs"], B["tabs"]
    ex = {}
    for sid, g in lcs.items():
        t = g.t.values; o = np.argsort(t)
        f = feats(t[o], g.r2.values[o], g.sig.values[o])
        ex[sid] = dict(stab=f["stab"], ybreak=f["ybreak"], gap_aligned=f["gap_aligned"])
    df = df.join(pd.DataFrame.from_dict(ex, orient="index"))
    df["gap_aligned"] = df.gap_aligned.fillna(False).astype(bool)
    thr = stab_thresholds(df)
    df["thr_stab"] = [thr[(f, b)] for f, b in zip(df.fold, df.gb)]
    df["devD"], df["devS"] = df.D - df.locD, df.S - df.locS
    comp = df[(df.role == "comparison") & df.testable]
    # injection on testable comparison stars of each fold
    hosts = pd.concat([comp[comp.fold == f].sample(min(a.hosts, int((comp.fold == f).sum())), random_state=5 + f)
                       for f in (0, 1)])
    global _J
    _J = dict(lcs=lcs, tabs=tabs, hosts=hosts)
    seeds = np.random.default_rng(20261213).integers(0, 2 ** 31, len(hosts))
    import multiprocessing as mp
    with mp.get_context("fork").Pool(max(1, min(4, os.cpu_count() or 1))) as pool:
        inj = pd.DataFrame([x for part in pool.imap_unordered(_host, list(zip(hosts.index, seeds)), chunksize=20) for x in part])
    if a.frozen:
        return confirm(a.outdir, df, comp, inj, B["meta"], *[float(x) for x in a.frozen.split(",")])
    # grid on the calibration fold
    grid = []
    for Z in Z_GRID:
        for DMIN in DMIN_GRID:
            for f in (0, 1):
                c = comp[comp.fold == f]
                rec, by = min_recovery(inj, Z, DMIN, f)
                grid.append(dict(Z=Z, DMIN=DMIN, fold=f, FA=float(flags(c, Z, DMIN).mean()) if len(c) else np.nan,
                                 n_comp=len(c), min_rec=rec, **by))
    G = pd.DataFrame(grid)
    cal = G[(G.fold == CAL_FOLD) & (G.FA <= FA_CAL)].sort_values(["min_rec", "Z", "DMIN"], ascending=[False, True, True])
    chosen = None if cal.empty else dict(Z=float(cal.iloc[0].Z), DMIN=float(cal.iloc[0].DMIN))
    out = dict(rule=__doc__.split("Usage")[0], n_comparison_testable=len(comp), n_hosts=len(hosts), stab_thresholds={f"{k[0]}_{k[1]}": v for k, v in thr.items()},
               chosen=chosen)
    if chosen:
        Z, DMIN = chosen["Z"], chosen["DMIN"]
        v = comp[comp.fold == VAL_FOLD]
        fa_val = float(flags(v, Z, DMIN).mean())
        rec_val, by_val = min_recovery(inj, Z, DMIN, VAL_FOLD)
        out["validation"] = dict(fold=VAL_FOLD, FA=fa_val, n_comp=len(v), min_recovery_0p5_G_le_12=rec_val, by_kind_sign=by_val,
                                 go=bool(fa_val <= FA_GATE and rec_val >= REC_GATE))
        inj["det"] = flags(inj, Z, DMIN)
        rec = inj.groupby(["kind", "A", "sign", "gb"]).det.mean().reset_index()
        rec.to_csv(os.path.join(a.outdir, "recovery05.csv"), index=False)
        # per G bin: pooled recovery over both folds (linear and step, both signs) and false alarms on all comparison stars
        comp = comp.assign(flag05=flags(comp, Z, DMIN))
        lim = {}
        for b in range(len(M.G_BINS) - 1):
            name = f"G{M.G_BINS[b]:g}-{M.G_BINS[b + 1]:g}"
            s = inj[(inj.gb == b) & inj.kind.isin(["linear", "step"])]
            mins = s.groupby(["A", "kind", "sign"]).det.mean().groupby("A").min()
            lim[name] = dict(n_comp=int((comp.gb == b).sum()), FA=float(comp[comp.gb == b].flag05.mean()) if (comp.gb == b).any() else np.nan,
                             min_recovery_by_A={f"{A:g}": float(x) for A, x in mins.items()},
                             episode_recovery_by_A={f"{A:g}": float(x) for A, x in inj[(inj.gb == b) & (inj.kind == "episode")].groupby("A").det.mean().items()})
        out["by_G"] = lim
        out["gap_aligned_frac_comparison"] = float(comp.gap_aligned.mean())
        out["unstable_frac_comparison"] = float((np.nan_to_num(comp.stab.values, nan=np.inf) > comp.thr_stab.values).mean())
        df["flag05"] = flags(df, Z, DMIN)
        cols = [c for c in df.columns if c not in ("twins",)]
        df[cols].to_csv(os.path.join(a.outdir, "stars_calib05.csv"), index=False)
    G.to_csv(os.path.join(a.outdir, "grid05.csv"), index=False)
    json.dump(out, open(os.path.join(a.outdir, "calib05.json"), "w"), indent=1, default=float)
    print(json.dumps({k: out.get(k) for k in ("chosen", "validation")}, indent=1, default=float))


def confirm(outdir, df, comp, inj, meta, Z, DMIN, gmin, gmax):
    """Frozen rule on fresh fields: GO if, over both folds and gmin <= G < gmax, the false-alarm rate on testable comparison
    stars is <= FA_GATE and the lower of linear fade and linear brightening recovery at TARGET mag is >= REC_GATE, and every
    shard finished (done) so the gate is never decided on part of the fields."""
    inG = lambda d: (d.G >= gmin) & (d.G < gmax)
    c = comp[inG(comp)]
    fa = float(flags(c, Z, DMIN).mean()) if len(c) else np.nan
    gmax_inc = np.nextafter(gmax, -np.inf)
    rec, by = min_recovery(inj, Z, DMIN, (0, 1), gmin=gmin, gmax=gmax_inc, kinds=("linear",))
    _, by_all = min_recovery(inj, Z, DMIN, (0, 1), gmin=gmin, gmax=gmax_inc, kinds=("linear", "step", "episode"))
    inj["det"] = flags(inj, Z, DMIN)
    inj.groupby(["kind", "A", "sign", "gb"]).det.mean().reset_index().to_csv(os.path.join(outdir, "recovery_confirm.csv"), index=False)
    hi = inj[inG(inj)]
    all_done = bool(meta.get("shards")) and all(x["done"] for x in meta["shards"])
    out = dict(mode="confirm", data=meta, all_shards_done=all_done, frozen=dict(Z=Z, DMIN=DMIN, gmin=gmin, gmax=gmax), n_comparison_testable_in_G=len(c),
               n_flagged_comparison_in_G=int(flags(c, Z, DMIN).sum()) if len(c) else 0, FA=fa,
               min_linear_recovery_0p5=rec, by_kind_sign_0p5=by_all,
               linear_recovery_by_A={f"{A:g}": float(v) for A, v in hi[hi.kind == "linear"].groupby("A").det.mean().items()},
               go=bool(all_done and np.isfinite(fa) and np.isfinite(rec) and fa <= FA_GATE and rec >= REC_GATE))
    df["flag05"] = flags(df, Z, DMIN) & (df.G >= gmin).values & (df.G < gmax).values
    cols = [x for x in df.columns if x not in ("twins",)]
    df[cols].to_csv(os.path.join(outdir, "stars_confirm.csv"), index=False)
    json.dump(out, open(os.path.join(outdir, "confirm.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))
    return out


if __name__ == "__main__":
    main()
