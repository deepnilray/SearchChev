"""Channel 1b pilot and pass/stop gate (EXHAUSTIVE.md): channel 1's frozen detector (realsky.py) on the DR4-unflagged
stars channel 1 skipped, namely stars that have a DR4 vari_summary row (DR4 processed them) but are not flagged VARIABLE.

Nothing is tuned here. The classifier, its threshold, the cheap cut, the Lomb-Scargle/eclipse shortcuts, the lunar rule
(deviation 2) and the temporal-consistency check are channel 1's frozen ones (results/realsky1/model, realsky.ch1_decide).
The pilot only measures, on 4 tiles never used by any other pilot, whether that detector behaves on the new population:
  - false-alarm rate on matched constants (DR4 NON_VARIABLE, RUWE < 1.4, isolated; an upper bound, since these are the
    very stars 1b searches and some are unrecognised variables);
  - recovery of DR4 VARIABLE stars of the ZTF-visible classes (realsky.ZTF_VISIBLE);
  - recovery of sinusoids injected into matched constants, at the injected period (or half/double).
Gates: exhaustive/PILOT_GATES.md, channel 1b (fixed 13 Dec 2026 before any 1b data); GATE below must match it.
"""
import json, os, time
import numpy as np, pandas as pd
from multiprocessing import Pool

from common import load_tile, constants, known, json_sha, file_sha, ROOT, PILOT_SEED, pilot_tiles

GATE = dict(fpr_max=0.005, inj_min=0.5, inj_cell="semi-amplitude >= 0.05 mag and period 0.05-20 d", known_min=0.5,
            min_constants=2000, inj_min_n=200, inj_min_processed=100, known_min_processed=100)
SEED_1B = PILOT_SEED + 1
N_TILES = 4
CAP_TARGETS, CAP_KNOWN, N_INJ = 3000, 400, 300
MODEL = os.path.join(ROOT, "results", "realsky1", "model")
_P = {}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def tiles_1b(man):
    """4 tiles from the same pool as the channel 7/8 pilot (common.pilot_tiles), excluding the tiles that pilot used."""
    used = {t["id"] for part in pilot_tiles(man) for t in part}
    pool = [t for t in man["search"] if 1e5 <= t.get("rows", 0) <= 4e5 and t["dec"] >= -25.0 and t["id"] not in used]
    pool = sorted(pool, key=lambda t: t["id"])
    rng = np.random.default_rng(SEED_1B)
    return [pool[i] for i in rng.choice(len(pool), N_TILES, replace=False)]


def load_frozen(model_dir=MODEL):
    """Channel 1's frozen pack, with the same consistency checks as realsky.run_search."""
    import joblib
    man = json.load(open(os.path.join(model_dir, "manifest.json")))
    rep = json.load(open(os.path.join(model_dir, "validation_report.json")))
    pack = joblib.load(os.path.join(model_dir, "frozen.joblib"))
    if pack["fingerprint"] != man["fingerprint"] or rep["fingerprint"] != man["fingerprint"]:
        raise SystemExit("STOP: model, report and manifest disagree")
    if not rep["validated"]:
        raise SystemExit("STOP: channel 1 model is not validated")
    va = pd.read_parquet(os.path.join(model_dir, "val_features.parquet"))
    cut = float(np.quantile(va[va.label == 1].iqr_over_err, 0.05))      # as realsky.run_search
    return dict(clf=pack["model"], thr=float(pack["threshold"]), cut=cut, fingerprint=man["fingerprint"])


def _init(model_dir):
    _P.update(load_frozen(model_dir))


def _job(a):
    import realsky as R
    t, m, e = a
    try:
        d = R.ch1_decide(R._feat((t, m, e)), t, m, e, _P["clf"], _P["thr"])
        return dict(ok=True, hit=d is not None, **(d or {}))
    except Exception as ex:          # one bad light curve must not stop the pilot
        return dict(ok=False, hit=False, error=str(ex)[:200])


def cheap_pass(df, cut):
    import realsky as R
    return np.array([R.cheap_stats(t, m, e) >= cut for t, m, e in zip(df.t.values, df.m.values, df.e.values)], bool)


def batched(pool, jobs, deadline, batch=16):
    out = []
    for i in range(0, len(jobs), batch):
        if time.time() > deadline:
            log(f"  deadline reached after {len(out)} of {len(jobs)} jobs"); break
        out += pool.map(_job, jobs[i:i + batch], chunksize=1)
    return out


def detect(df, pool, cut, cap, rng, deadline):
    """Channel 1's decision on the rows of df that pass the cheap cut (at most `cap`, seeded random, until the deadline).
    Returns (n, n_cheap, processed DataFrame with columns hit, ok, period, ...)."""
    cp = cheap_pass(df, cut)
    c = df[cp]
    if len(c) > cap:
        c = c.iloc[np.sort(rng.choice(len(c), cap, replace=False))]
    out = batched(pool, list(zip(c.t.values, c.m.values, c.e.values)), deadline)
    c = c.iloc[:len(out)].copy()
    for k in ("ok", "hit", "score", "ecl", "period", "lunar", "lunar_rho", "lunar_p", "early_period", "late_period"):
        c[k] = [r.get(k, np.nan) for r in out]
    c["hit"] = c.hit.astype(bool)
    return len(df), int(cp.sum()), c


def rate(n, n_cheap, proc):
    """Pass rate over all n rows: cheap-cut rate x pass rate among the processed rows (None if not measurable)."""
    if n == 0:
        return None
    if n_cheap == 0:
        return 0.0
    if len(proc) == 0:
        return None
    return (n_cheap / n) * float(proc.hit.mean())


def inj_rate(df):
    """Injection recovery corrected for the deadline: (cheap-cut pass fraction among all injections) x (recovered
    fraction among the processed cheap-cut survivors). Returns (rate or None, number of processed survivors)."""
    if len(df) == 0:
        return None, 0
    proc = df[df.cheap & df.processed]
    if not df.cheap.any():
        return 0.0, 0
    if len(proc) == 0:
        return None, 0
    return float(df.cheap.mean() * proc.recovered.mean()), int(len(proc))


def inj_binned(df, by, edges):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        r, k = inj_rate(df[(df[by] >= lo) & (df[by] < hi)])
        out.append(dict(lo=float(lo), hi=float(hi), n=int(((df[by] >= lo) & (df[by] < hi)).sum()), processed=k, rate=r))
    return out


def period_match(found, true, tol=0.01):
    return bool(np.isfinite(found)) and any(abs(found - k * true) / (k * true) < tol for k in (1.0, 0.5, 2.0))


def inject_sine(t, m, rng):
    P = float(np.exp(rng.uniform(np.log(0.05), np.log(50.0))))
    A = float(np.exp(rng.uniform(np.log(0.01), np.log(0.3))))      # semi-amplitude, mag
    ph = float(rng.uniform(0, 2 * np.pi))
    return m + A * np.sin(2 * np.pi * t / P + ph), dict(inj_period=P, inj_amp=A)


def run(a, tiles, cache, scratch, out):
    import realsky as R
    fz = load_frozen()
    thr = dict(channel="1b", frozen_fingerprint=fz["fingerprint"], score_thr=fz["thr"], cheap_cut=fz["cut"],
               gates=GATE, tiles=[t["id"] for t in tiles],
               code_sha=file_sha([os.path.join(ROOT, f) for f in ("realsky.py", "lunar_alias.py")]
                                 + [os.path.join(ROOT, "exhaustive", f) for f in ("ch01b.py", "common.py")]))
    thr["hash"] = json_sha(thr); json.dump(thr, open(os.path.join(out, "thresholds.json"), "w"), indent=1)
    log("frozen detector", thr)
    rng = np.random.default_rng(SEED_1B)
    t_start = time.time(); budget = a.budget_min * 60
    hits, inj_rows, tile_rows = [], [], []
    known_classes = {c.upper() for c in R.ZTF_VISIBLE}
    with Pool(a.workers, initializer=_init, initargs=(MODEL,)) as pool:
        for j, tile in enumerate(tiles):
            share = t_start + budget * (j + 1) / len(tiles)
            log("tile", tile["id"]); d = load_tile(tile, cache, scratch)
            t0 = time.time()
            tg = d[R.target_mask(d, "ch1b").values]
            n, nc, pr = detect(tg, pool, fz["cut"], CAP_TARGETS, rng, t0 + 0.55 * (share - t0))
            sec_per = (time.time() - t0) / max(len(pr), 1)
            cst_ids = set(constants(d).source_id.values)
            in_c = tg.source_id.isin(cst_ids).values
            cn, cnc, cpr = int(in_c.sum()), int(cheap_pass(tg[in_c], fz["cut"]).sum()), pr[pr.source_id.isin(cst_ids)]
            kn = known(d); kn = kn[kn.best_class_name.astype(str).str.upper().isin(known_classes)]
            kn_n, kn_nc, kpr = detect(kn, pool, fz["cut"], CAP_KNOWN, rng, time.time() + 0.45 * (share - time.time()))
            # injections into matched constants
            cst = constants(d)
            pick = cst.iloc[rng.choice(len(cst), min(N_INJ, len(cst)), replace=False)] if len(cst) else cst
            jobs, pars = [], []
            for t, m, e in zip(pick.t.values, pick.m.values, pick.e.values):
                m2, p = inject_sine(t, m, rng)
                p["cheap"] = bool(R.cheap_stats(t, m2, e) >= fz["cut"]); pars.append(p); jobs.append((t, m2, e))
            res = batched(pool, [jb for jb, p in zip(jobs, pars) if p["cheap"]], share)
            k = 0
            for p in pars:
                if p["cheap"]:
                    if k < len(res):
                        x = res[k]; k += 1
                        p["processed"] = True
                        p["recovered"] = bool(x["hit"] and period_match(x.get("period", np.nan), p["inj_period"]))
                    else:
                        p["processed"] = False; p["recovered"] = False
                else:
                    p["processed"] = True; p["recovered"] = False        # the cheap cut drops it: a miss
                p["tile"] = tile["id"]; inj_rows.append(p)
            tile_rows.append(dict(tile=tile["id"], targets=n, targets_cheap=nc, targets_processed=len(pr),
                                  targets_hits=int(pr.hit.sum()), sec_per_featurized=sec_per,
                                  targets_U1=int((tg.u_state == "U1").sum()), targets_U2=int((tg.u_state == "U2").sum()),
                                  constants=cn, constants_cheap=cnc, constants_processed=len(cpr),
                                  constants_hits=int(cpr.hit.sum()) if len(cpr) else 0,
                                  known=kn_n, known_cheap=kn_nc, known_processed=len(kpr),
                                  known_hits=int(kpr.hit.sum()) if len(kpr) else 0))
            hits.append(pr[pr.hit].assign(n_targets=n, n_processed=len(pr)))
            log("  tile summary", tile_rows[-1])
    T = pd.DataFrame(tile_rows)
    # false-alarm rate: per-tile cheap-cut rate x pass rate among processed constants, weighted by constants
    fpr_num, fpr_den, fpr_undefined = 0.0, 0, False
    for r in tile_rows:
        cp = pd.DataFrame(dict(hit=[True] * r["constants_hits"] + [False] * (r["constants_processed"] - r["constants_hits"])))
        x = rate(r["constants"], r["constants_cheap"], cp)
        if x is None and r["constants"] > 0:
            fpr_undefined = True
        elif x is not None:
            fpr_num += x * r["constants"]; fpr_den += r["constants"]
    fpr = fpr_num / fpr_den if fpr_den else None
    kest, kden, k_undefined = 0.0, 0, False
    for r in tile_rows:
        kp = pd.DataFrame(dict(hit=[True] * r["known_hits"] + [False] * (r["known_processed"] - r["known_hits"])))
        x = rate(r["known"], r["known_cheap"], kp)
        if x is None and r["known"] > 0:
            k_undefined = True
        elif x is not None:
            kest += x * r["known"]; kden += r["known"]
    known_rate = kest / kden if kden else None
    inj = pd.DataFrame(inj_rows, columns=["inj_period", "inj_amp", "cheap", "processed", "recovered", "tile"])
    for c in ("cheap", "processed", "recovered"):
        inj[c] = inj[c].astype(bool)
    inj.to_csv(os.path.join(out, "injections.csv"), index=False)
    cell = inj[(inj.inj_amp >= 0.05) & (inj.inj_period <= 20)]
    cell_rate, cell_proc = inj_rate(cell)
    n_const_proc = int(T.constants_processed.sum()) if len(T) else 0
    n_known_proc = int(T.known_processed.sum()) if len(T) else 0
    checks = dict(fpr=bool(fpr is not None and not fpr_undefined and fpr <= GATE["fpr_max"]
                           and n_const_proc >= GATE["min_constants"]),
                  injection=bool(cell_rate is not None and cell_rate >= GATE["inj_min"] and len(cell) >= GATE["inj_min_n"]
                                 and cell_proc >= GATE["inj_min_processed"]),
                  known=bool(known_rate is not None and not k_undefined and known_rate >= GATE["known_min"]
                             and n_known_proc >= GATE["known_min_processed"]))
    sec_per_target = None
    if len(T) and T.targets.sum():
        # worker-seconds per target star (featurizing only the cheap-cut survivors), to plan the full run
        sec_per_target = float((T.sec_per_featurized * T.targets_cheap).sum() / T.targets.sum())
    rep = dict(channel="1b", thresholds=thr, tiles=tile_rows, fpr_sealed_constants=fpr, fpr_undefined=fpr_undefined,
               constants_processed=n_const_proc, known_rate=known_rate, known_undefined=k_undefined,
               known_processed=n_known_proc,
               injection_gate_cell=dict(n=int(len(cell)), processed_cheap_pass=cell_proc, rate=cell_rate),
               injection_by_amp=inj_binned(inj, "inj_amp", [0.01, 0.03, 0.05, 0.1, 0.3]),
               injection_by_period=inj_binned(inj, "inj_period", [0.05, 0.3, 1, 5, 20, 50]),
               worker_seconds_per_target=sec_per_target, gates=GATE, checks=checks)
    h = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame()
    return rep, h
