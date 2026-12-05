"""Injection-recovery for the DR4 bulk search.  Synthetic signals are added to real Gaia DR4 light curves (quiet southern
stars from sealed validation files) and the unchanged survey code (dr4bulk.analyse_source, lc_cuts, events.search_*) is run on them.
  python inject.py OUTDIR FILE.parquet [FILE2 ...]  [--n 1000]
Classes: sine (periodic, 0.03-20 d, semi-amplitude 0.02-0.5 mag), eclipse (detached EB, depth 0.1-1 mag, 0.3-30 d),
dip (single trapezoidal dimming, depth 0.15-1.5 mag, 5-200 d), step (lasting change 0.3-1 mag).  Uninjected stars give the
false-positive rate of the same cuts.  Completeness is tabulated against amplitude, period and magnitude."""
import os, sys, json, time, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4bulk as d, events as ev

def make_signal(kind, t, rng):
    """returns (delta_mag(t), params dict)"""
    T = t.max() - t.min()
    if kind == "sine":
        P = float(np.exp(rng.uniform(np.log(0.03), np.log(20)))); A = float(np.exp(rng.uniform(np.log(0.02), np.log(0.5))))
        return A * np.sin(2 * np.pi * t / P + rng.uniform(0, 2 * np.pi)), dict(P=P, amp=2 * A)       # amp = peak-to-peak
    if kind == "eclipse":
        P = float(np.exp(rng.uniform(np.log(0.3), np.log(30)))); D = float(rng.uniform(0.1, 1.0)); w = float(rng.uniform(0.03, 0.08))
        ph = ((t / P + rng.uniform()) % 1.0)
        prim = np.exp(-0.5 * (np.minimum(ph, 1 - ph) / w) ** 2); sec = np.exp(-0.5 * ((ph - 0.5) / w) ** 2)
        return D * prim + 0.4 * D * sec, dict(P=P, amp=D)
    if kind == "dip":
        dur = float(np.exp(rng.uniform(np.log(5), np.log(200)))); D = float(rng.uniform(0.15, 1.5)); t0 = rng.uniform(t.min() + 0.1 * T, t.max() - 0.1 * T - dur)
        x = (t - t0) / dur; ramp = 0.15
        prof = np.clip(np.minimum(x / ramp, (1 - x) / ramp), 0, 1) * ((x > 0) & (x < 1))
        return D * prof, dict(P=dur, amp=D)
    if kind == "step":
        D = float(rng.uniform(0.3, 1.0)); t0 = rng.uniform(t.min() + 0.2 * T, t.max() - 0.2 * T)
        return D * (t > t0), dict(P=T, amp=D)
    raise ValueError(kind)

_G = {}
def run_one(i):
    kind, sid, t, m, e, seed = _G["jobs"][i]
    rng = np.random.default_rng(seed)
    par = dict(P=np.nan, amp=np.nan)
    if kind != "none":
        dm, par = make_signal(kind, t, rng); m = m + dm
    out = d.analyse_source(t, m, e, do_events=kind in ("dip", "step", "none") or _G["events_all"])
    r = dict(source_id=sid, kind=kind, seed=seed, inj_P=par["P"], inj_amp=par["amp"], gmed=float(np.median(m)), n=len(t))
    r["ls_passed"] = "ls" in out
    if "ls" in out:
        f, pw, fap, med, chi2, amp = out["ls"]
        r.update(ls_period=1 / f, ls_fap=fap, ls_amp=amp)
        A = pd.DataFrame([dict(passed=True, period=1 / f, fap=fap, amp=amp, gmed=med)])
        ok, alias = d.lc_cuts(A); r["lc_cut_pass"] = bool(ok[0]); r["alias"] = alias[0]
        if kind in ("sine", "eclipse"):
            q = (1 / f) / par["P"]
            r["match"] = "exact" if abs(q - 1) < 0.015 else "half" if abs(q - 0.5) < 0.008 else "double" if abs(q - 2) < 0.03 else "wrong"
    else:
        r.update(lc_cut_pass=False, alias="", match="")
    r["feat"] = out.get("feat")
    return r

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("files", nargs="+"); ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--events-all", action="store_true"); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); t0 = time.time()
    rng = np.random.default_rng(20261205)
    base = []
    for fn in a.files:
        ep = d.read_rowgroups("Photometry/EpochPhotometry/" + fn, ["source_id", "g_obs_time", "g_mag", "g_flux_over_error"])
        ep = ep[np.isfinite(ep.g_mag) & np.isfinite(ep.g_flux_over_error) & (ep.g_flux_over_error > 0) & np.isfinite(ep.g_obs_time)]
        sid = ep.source_id.values; cuts = np.flatnonzero(np.diff(sid)) + 1; st = np.r_[0, cuts]; en = np.r_[cuts, len(sid)]
        gs = d.table_rows("GaiaSource", int(sid.min()), int(sid.max()), ["source_id", "dec", "ruwe"], "").drop_duplicates("source_id").set_index("source_id")
        dec = gs.dec.reindex(sid[st]).values
        tt = ep.g_obs_time.values.astype(float); mm = ep.g_mag.values.astype(float); ee = np.hypot(1.0857 / ep.g_flux_over_error.values.astype(float), d.ERR_FLOOR)
        for k, (s, e_) in enumerate(zip(st, en)):
            if not (dec[k] < -30) or e_ - s < 60: continue
            o = np.argsort(tt[s:e_]); t, m, e = tt[s:e_][o], mm[s:e_][o], ee[s:e_][o]
            if not (12 <= np.median(m) <= 19): continue
            _, chi2, amp = d.prefilter_stats(t, m, e)
            if chi2 < 1.6 and amp < 0.05: base.append((int(sid[s]), t, m, e))
        print("base stars", len(base), flush=True)
    jobs = []; seed = 0
    # n per class: sine 2n, eclipse n, dip n, step n/2, none n
    plan = ["sine"] * (2 * a.n) + ["eclipse"] * a.n + ["dip"] * a.n + ["step"] * (a.n // 2) + ["none"] * a.n
    for kind, b in zip(plan, rng.choice(len(base), size=len(plan), replace=True)):
        sid, t, m, e = base[b]; seed += 1; jobs.append((kind, sid, t, m, e, 1000 + seed))
    _G["jobs"] = jobs; _G["events_all"] = a.events_all
    import multiprocessing as mp
    nw = int(os.environ.get("NWORKERS", os.cpu_count() or 1))
    with mp.get_context("fork").Pool(nw) as pool: res = pool.map(run_one, range(len(jobs)), chunksize=16)
    # rare-event searches on the same feature rows
    rows = []
    for r in res:
        f = r.pop("feat")
        if f is None: continue
        f = dict(f); f.update(source_id=len(rows), parallax=5.0, parallax_error=0.1, pmra=10., pmdec=0., bp_rp=1.0, phot_g_mean_mag=r["gmed"], gaia_class="STAR",
                              flagged_variable=False, possible_variable=False, ruwe=1.0, nb_g_3as=np.nan); f["_row"] = len(rows); rows.append((f, r))
    F = pd.DataFrame([x[0] for x in rows]); F["source_id"] = np.arange(len(F))
    hits = {nm: set(fn(F)["source_id"].astype(int)) for nm, fn in (("dips", ev.search_dips), ("impact", ev.search_impact), ("step", ev.search_step))}
    for i, (f, r) in enumerate(rows):
        for nm in hits: r["ev_" + nm] = i in hits[nm]
    R = pd.DataFrame(res)
    for nm in ("dips", "impact", "step"):
        if "ev_" + nm not in R: R["ev_" + nm] = False
        R["ev_" + nm] = R["ev_" + nm].fillna(False).astype(bool)
    R["rec_periodic"] = R.lc_cut_pass & R.match.isin(["exact", "half", "double"])
    R["rec_exact"] = R.lc_cut_pass & (R.match == "exact")
    R["rec_event"] = R.ev_dips | R.ev_impact | R.ev_step
    R.round({"inj_P": 5, "inj_amp": 4, "gmed": 3, "ls_period": 6, "ls_amp": 4}).to_csv(os.path.join(a.out, "inject_results.csv"), index=False)
    # --- summaries
    S = {}
    for kind in ("sine", "eclipse"):
        g = R[R.kind == kind]; S[kind] = dict(n=len(g), recovered_any_harmonic=float(g.rec_periodic.mean()), recovered_exact=float(g.rec_exact.mean()),
                                              passed_prefilter=float(g.ls_passed.mean()))
    for kind in ("dip", "step"):
        g = R[R.kind == kind]; S[kind] = dict(n=len(g), recovered=float(g.rec_event.mean()), by_class={nm: float(g["ev_" + nm].mean()) for nm in ("dips", "impact", "step")})
    g = R[R.kind == "none"]; S["none"] = dict(n=len(g), periodic_candidate_rate=float(g.lc_cut_pass.mean()), event_rate=float(g.rec_event.mean()))
    json.dump(S, open(os.path.join(a.out, "inject_summary.json"), "w"), indent=1)
    tabs = []
    for kind, col in (("sine", "rec_periodic"), ("eclipse", "rec_periodic"), ("dip", "rec_event"), ("step", "rec_event")):
        g = R[R.kind == kind].copy()
        for var, bins in (("inj_amp", [0, .05, .1, .2, .4, .7, 1.0, 1.6]), ("inj_P", [0, .1, .3, 1, 3, 10, 30, 1e4]), ("gmed", [12, 14, 15, 16, 17, 18, 19.5])):
            g["bin"] = pd.cut(g[var], bins)
            t = g.groupby("bin", observed=True)[col].agg(["mean", "size"]).reset_index(); t.insert(0, "var", var); t.insert(0, "kind", kind); t["bin"] = t["bin"].astype(str); tabs.append(t)
    pd.concat(tabs).round(3).to_csv(os.path.join(a.out, "inject_completeness.csv"), index=False)
    print(json.dumps(S, indent=1)); print("seconds", round(time.time() - t0))
if __name__ == "__main__": main()
