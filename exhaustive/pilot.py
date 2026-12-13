"""Pilot and pass/stop gate for one channel of the exhaustive search (channels 1b, 7 and 8 so far).

  python exhaustive/pilot.py --channel 8 --out work/ch08
  python exhaustive/pilot.py --channel 7 --phase dev --part K --out dev7     (K = 0..3, one job each), then
  python exhaustive/pilot.py --channel 7 --phase sealed --dev-dir dev7 --out work/ch07

Dev tiles set the thresholds; the thresholds are written and hashed (thresholds.json) BEFORE any sealed tile is read;
sealed tiles then give the false-alarm rate on matched constant stars, known-variable recovery, injection recovery and the
pilot hits. Gates are fixed in exhaustive/PILOT_GATES.md (and below, GATES) before any pilot data. Writes:
  pilot_report.json   aggregate numbers and the PASS/STOP verdict (no star identifiers)
  thresholds.json     frozen thresholds with hash
  candidates_raw.csv  pilot hits on sealed tiles (sealed with seal.py before publishing, never edited)
  injections.csv      every injection and its outcome (no star identifiers)
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import (pilot_tiles, load_tile, targets, constants, known, json_sha, file_sha, binned_rate, ROOT, lunar_reject,
                    PILOT_SEED)
import ch07_bls as c7
import ch08_aperiodic as c8

GATES = {
    7: dict(fpr_max=0.002, inj_min=0.5, inj_cell="depth >= 0.1 mag and period <= 30 d", added_min=0.10,
            known_classes=["ECL"], known_min=0.30),
    8: dict(fpr_max=0.002, inj_min=0.5, cells=c8.GATE_CELLS,
            known_classes=["ECL", "RR", "CEP", "T2CEP", "LPV", "YSO", "CV", "RS"], known_min=0.50),
}
SNR_FLOOR = 7.0
CAP_DEV, CAP_SEALED, CAP_KNOWN, N_INJ7 = 400, 500, 200, 250
N_INJ8 = 400          # per kind per sealed tile


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def batched(pool, fn, jobs, deadline, batch=16):
    """pool.map in small batches, stopping cleanly at the deadline (no work left queued in the pool)."""
    out = []
    for i in range(0, len(jobs), batch):
        if time.time() > deadline:
            log(f"  deadline reached after {len(out)} of {len(jobs)} jobs"); break
        out += pool.map(fn, jobs[i:i + batch], chunksize=1)
    return out


def pass_col(r, thr):
    return pd.Series([c7.passes(x, thr) for x in r.to_dict("records")], index=r.index, dtype=bool)


# --------------------------------------------------------------- channel 7 ---
def _bls_job(a):
    t, m, e = a
    try:
        return c7.bls(t, m, e)
    except Exception as ex:          # a single bad light curve must not stop the pilot
        return dict(error=str(ex)[:200])


def _pf(df):
    return np.array([c7.prefilter(t, m, e) for t, m, e in zip(df.t.values, df.m.values, df.e.values)], bool)


def run_bls(df, pool, cap, rng, deadline):
    """BLS on at most `cap` rows (seeded random), stopping at the deadline. Returns rows that were processed."""
    if len(df) > cap:
        df = df.iloc[np.sort(rng.choice(len(df), cap, replace=False))]
    out = batched(pool, _bls_job, list(zip(df.t.values, df.m.values, df.e.values)), deadline)
    df = df.iloc[:len(out)].copy()
    for key in ("period", "duration", "t0", "snr", "snr_red", "beta", "max_night_frac", "depth", "n_in", "nights_in", "n_freq"):
        df[key] = [r.get(key, np.nan) if r else np.nan for r in out]
    df["bls_error"] = [bool(r and "error" in r) for r in out]
    return df


FPR_TARGET7 = 0.0005      # version 2: threshold target, 4x under the 0.002 gate
CAP_DEV7 = 1500           # dev constants run through BLS per dev part (one dev tile per parallel job)
MIN_DEV7 = 2000           # fewer dev BLS runs than this in total: STOP, the threshold cannot be trusted


def code_sha7():
    return file_sha([os.path.join(HERE, f) for f in ("ch07_bls.py", "common.py", "pilot.py")] + [os.path.join(ROOT, "lunar_alias.py")])


def channel7_dev(a, dev, cache, scratch, out):
    """One dev part: BLS on up to CAP_DEV7 prefilter-passing constants of dev tile `a.part`; writes dev7_part<k>.json
    (S/N values only, no star identifiers)."""
    tile = dev[a.part]
    rng = np.random.default_rng(700 + a.part)
    t_start = time.time()
    with Pool(a.workers) as pool:
        log("dev tile", tile["id"]); d = load_tile(tile, cache, scratch)
        cst = constants(d); pf = _pf(cst)
        r = run_bls(cst[pf], pool, CAP_DEV7, rng, t_start + a.budget_min * 60)
        ok = pass_col(r, 0.0)                            # every criterion except the S/N threshold
        snrs = [float(x) if k else 0.0 for x, k in zip(r.snr_red.values, ok.values)]
    res = dict(part=a.part, tile=tile["id"], n_constants=len(cst), n_prefilter=int(pf.sum()), n_bls=len(snrs),
               snrs=snrs, code_sha=code_sha7(), version=c7.VERSION)
    json.dump(res, open(os.path.join(out, f"dev7_part{a.part}.json"), "w"))
    log("dev part done", {k: v for k, v in res.items() if k != "snrs"})


def channel7(a, dev, sealed, cache, scratch, out):
    rng = np.random.default_rng(7)
    t_start = time.time(); budget = a.budget_min * 60
    rep = dict(channel=7)
    with Pool(a.workers) as pool:
        # ---------------- dev: threshold from every dev part (all must exist and come from this code)
        parts = [json.load(open(os.path.join(a.dev_dir, f"dev7_part{k}.json"))) for k in range(len(dev))]
        if any(p["code_sha"] != code_sha7() for p in parts):
            raise SystemExit("STOP: dev parts were made by different code")
        snrs = [x for p in parts for x in p["snrs"]]
        n_c = sum(p["n_constants"] for p in parts); n_pf = sum(p["n_prefilter"] for p in parts)
        pf_rate = n_pf / max(n_c, 1)
        lvl = 1.0 - min(1.0, FPR_TARGET7 / max(pf_rate, 1e-9))
        q = float(np.quantile(snrs, lvl)) if snrs and lvl > 0 else 0.0
        thr = dict(channel=7, version=c7.VERSION, snr_thr=max(q, SNR_FLOOR), statistic="snr_red", fpr_target=FPR_TARGET7,
                   dev_prefilter_rate=pf_rate, dev_n_bls=len(snrs), quantile_level=lvl, dev_tiles=[p["tile"] for p in parts],
                   code_sha=code_sha7())
        thr["hash"] = json_sha(thr); json.dump(thr, open(os.path.join(out, "thresholds.json"), "w"), indent=1)
        log("frozen thresholds", thr)
        if len(snrs) < MIN_DEV7:                          # threshold not trustworthy: stop before reading sealed tiles
            rep.update(thresholds=thr, checks=dict(dev_sample=False), gates=GATES[7])
            return rep, pd.DataFrame()
        T = thr["snr_thr"]
        # ---------------- sealed
        from eulerattack import features
        hits, inj_rows, fpr_num, fpr_den, kn_rows, cls_counts = [], [], 0.0, 0, [], {}
        fpr_undefined = False; n_c_proc = 0
        for j, tile in enumerate(sealed):
            log("sealed tile", tile["id"]); d = load_tile(tile, cache, scratch)
            for c, n in d[d.u_state == "KNOWN"].best_class_name.astype(str).value_counts().items():
                cls_counts[c] = cls_counts.get(c, 0) + int(n)
            share = t_start + budget * (j + 1) / len(sealed)
            tg = targets(d); pf = _pf(tg)
            r = run_bls(tg[pf], pool, CAP_SEALED, rng, share - 0.5 * (share - time.time()))
            r["pass"] = pass_col(r, T)
            # constants among the processed targets give the false-alarm rate, scaled by their prefilter rate
            cst_ids = set(constants(d).source_id.values)
            rc = r[r.source_id.isin(cst_ids)]
            n_c = len(cst_ids); pf_c = int(pf[tg.source_id.isin(cst_ids).values].sum())
            n_c_proc += len(rc)
            if len(rc):
                fpr_num += (pf_c / max(n_c, 1)) * float(rc["pass"].mean()) * n_c
                fpr_den += n_c
            elif pf_c == 0:
                fpr_den += n_c                            # no constant passed the prefilter: none can be a false alarm
            else:
                fpr_undefined = True                      # constants passed the prefilter but none was processed
            hits.append(r[r["pass"]].assign(n_prefilter=int(pf.sum()), n_processed=len(r)))
            kn = known(d, GATES[7]["known_classes"])
            kpf = _pf(kn); kr = run_bls(kn[kpf], pool, CAP_KNOWN, rng, share - 0.3 * (share - time.time()))
            kr["pass"] = pass_col(kr, T)
            kn_rows.append(dict(tile=tile["id"], n=len(kn), prefilter=int(kpf.sum()), processed=len(kr),
                                passed=int(kr["pass"].sum())))
            # injections into constants
            cst = constants(d)
            pick = cst.iloc[rng.choice(len(cst), min(N_INJ7, len(cst)), replace=False)]
            jobs, pars = [], []
            for t, m, e in zip(pick.t.values, pick.m.values, pick.e.values):
                m2, p = c7.inject(t, m, rng); p["pf"] = bool(c7.prefilter(t, m2, e)); pars.append(p)
                jobs.append((t, m2, e))
            res = batched(pool, _bls_job, [jb for jb, p in zip(jobs, pars) if p["pf"]], share)
            k = 0
            for (t, m2, e), p in zip(jobs, pars):
                if p["pf"] and k < len(res):
                    x = res[k]; k += 1
                    p["processed"] = True
                    p["recovered"] = bool("error" not in x and c7.passes(x, T)
                                          and c7.period_match(x["period"], p["inj_period"]))
                    if p["recovered"]:
                        try:
                            f = features(pd.DataFrame(dict(mjd=t, mag=m2, magerr=e)))
                            p["ch1_shortcut"] = bool(f and (f["ls_pass"] or f["ecl_pass"]))
                        except Exception:
                            p["ch1_shortcut"] = False         # channel 1 would have dropped this star
                elif p["pf"]:
                    p["processed"] = False; p["recovered"] = False
                else:
                    p["processed"] = True; p["recovered"] = False
                p["tile"] = tile["id"]; inj_rows.append(p)
            log(f"  tile {tile['id']}: targets {len(tg)}, prefilter {int(pf.sum())}, processed {len(r)}, hits {int(r['pass'].sum())}")
    inj = pd.DataFrame(inj_rows, columns=["inj_period", "inj_duration", "inj_depth", "inj_t0", "pf", "processed",
                                          "recovered", "ch1_shortcut", "tile"])
    inj = inj[inj.processed.astype(bool)]
    inj["recovered"] = inj.recovered.astype(bool)
    inj.to_csv(os.path.join(out, "injections.csv"), index=False)
    cell = inj[(inj.inj_depth >= 0.1) & (inj.inj_period <= 30)]
    rec = inj[inj.recovered]
    added = float((~rec.ch1_shortcut.fillna(True).astype(bool)).mean()) if len(rec) else 0.0
    # known stars that passed the prefilter but were not processed (cap, deadline) are not counted as misses
    est = sum(r["prefilter"] * (r["passed"] / r["processed"]) for r in kn_rows if r["processed"] > 0)
    known_undefined = any(r["processed"] == 0 and r["prefilter"] > 0 for r in kn_rows)
    n_known = sum(r["n"] for r in kn_rows)
    known_rate = float(est / n_known) if n_known else 0.0
    fpr = fpr_num / max(fpr_den, 1)
    g = GATES[7]
    checks = dict(dev_sample=bool(thr["dev_n_bls"] >= MIN_DEV7),
                  fpr=bool(fpr <= g["fpr_max"] and fpr_den > 0 and not fpr_undefined),
                  injection=bool((float(cell.recovered.mean()) if len(cell) else 0.0) >= g["inj_min"]),
                  added_value=bool(added >= g["added_min"]),
                  known=bool(known_rate >= g["known_min"] and not known_undefined))
    rep.update(thresholds=thr, fpr_sealed_constants=fpr, constants_sealed=fpr_den, constants_processed=n_c_proc,
               injection_gate_cell=dict(n=len(cell), rate=float(cell.recovered.mean()) if len(cell) else None),
               injection_by_depth=binned_rate(inj, "recovered", "inj_depth", [0.03, 0.1, 0.3, 0.6]),
               injection_by_period=binned_rate(inj, "recovered", "inj_period", [0.3, 3, 30, 150]),
               injection_by_duration=binned_rate(inj, "recovered", "inj_duration", [0.04, 0.1, 0.2, 0.5]),
               recovered_not_by_channel1_shortcuts=added, known_ecl=kn_rows, known_rate=known_rate, known_undefined=known_undefined,
               fpr_undefined=fpr_undefined,
               known_class_counts=cls_counts, gates=g, checks=checks)
    h = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame()
    return rep, h


# --------------------------------------------------------------- channel 8 ---
def _stats_job(a):
    try:
        return c8.stats(*a)
    except Exception:
        return None


def _periodic(t, m, e):
    try:
        return c8.periodic_flag(t, m, e)
    except Exception:
        return (None, np.nan)


def lunar_pass(passed, df):
    """Deviations 1-2 (EXHAUSTIVE.md log): a star that passes the score but is strongly periodic (periodic_flag) at a
    hard lunar window, or at a lunar harmonic that fails the lunar-phase test, is rejected.  The periodogram runs only
    on stars that passed the score."""
    out = passed.copy()
    for i in passed.index[passed.values]:
        flag, p = _periodic(df.t[i], df.m[i], df.e[i])
        if flag and lunar_reject(p, df.t[i], df.m[i], df.e[i]):
            out[i] = False
    return out


def stat_frame(df, pool):
    res = pool.map(_stats_job, list(zip(df.t.values, df.m.values, df.e.values)), chunksize=50)
    keep = [i for i, r in enumerate(res) if r]
    s = pd.DataFrame([res[i] for i in keep])
    return pd.concat([df.iloc[keep].reset_index(drop=True), s], axis=1)


def channel8(a, dev, sealed, cache, scratch, out):
    rng = np.random.default_rng(8)
    rep = dict(channel=8)
    with Pool(a.workers) as pool:
        ref = []
        for tile in dev:
            log("dev tile", tile["id"]); ref.append(stat_frame(constants(load_tile(tile, cache, scratch)), pool))
        ref = pd.concat(ref, ignore_index=True)
        if len(ref) == 0 or "med_mag" not in ref:
            raise SystemExit("STOP: no dev constant star survived; no threshold can be set")
        table = c8.reference_table(ref)
        c8.add_tails(table, ref.to_dict("records"))      # version 3: per-component dev-constant tails
        T = c8.threshold([c8.score(r, table) for r in ref.to_dict("records")])
        thr = dict(channel=8, score_thr=T, table=table, dev_constants=len(ref), dev_tiles=[t["id"] for t in dev],
                   code_sha=file_sha([os.path.join(HERE, f) for f in ("ch08_aperiodic.py", "common.py", "pilot.py")] + [os.path.join(ROOT, "lunar_alias.py")]),
                   version=c8.VERSION)
        thr["hash"] = json_sha(thr); json.dump(thr, open(os.path.join(out, "thresholds.json"), "w"), indent=1)
        log("frozen threshold", T, thr["hash"])
        hits, inj_rows, fp, nc, kn_rows, cls_counts = [], [], 0, 0, [], {}
        for tile in sealed:
            log("sealed tile", tile["id"]); d = load_tile(tile, cache, scratch)
            for c, n in d[d.u_state == "KNOWN"].best_class_name.astype(str).value_counts().items():
                cls_counts[c] = cls_counts.get(c, 0) + int(n)
            tg = stat_frame(targets(d), pool)
            tg["score"] = [c8.score(r, table) for r in tg.to_dict("records")]
            tg["pass"] = lunar_pass(tg.score >= T, tg)
            cst = set(constants(d).source_id.values)
            c = tg[tg.source_id.isin(cst)]; fp += int(c["pass"].sum()); nc += len(c)
            hh = tg[tg["pass"]].copy()
            per = [_periodic(t, m, e) for t, m, e in zip(hh.t.values, hh.m.values, hh.e.values)]
            hh["periodic"] = [p[0] for p in per]; hh["ls_period"] = [p[1] for p in per]
            hits.append(hh)
            kn = stat_frame(known(d, GATES[8]["known_classes"]), pool)
            kp = list(lunar_pass(pd.Series([c8.score(r, table) >= T for r in kn.to_dict("records")], index=kn.index, dtype=bool), kn))
            kn_rows.append(dict(tile=tile["id"], n=len(kn), passed=int(np.sum(kp))))
            cpick = constants(d)
            for kind in c8.KINDS:
                pick = cpick.iloc[rng.choice(len(cpick), min(N_INJ8, len(cpick)), replace=False)]
                jobs, pars = [], []
                for t, m, e in zip(pick.t.values, pick.m.values, pick.e.values):
                    m2, p = c8.inject(t, m, rng, kind); jobs.append((t, m2, e)); pars.append(p)
                res = pool.map(_stats_job, jobs, chunksize=50)
                for r, p in zip(res, pars):
                    p["recovered"] = bool(r and c8.score(r, table) >= T); p["tile"] = tile["id"]; inj_rows.append(p)
            log(f"  tile {tile['id']}: targets {len(tg)}, hits {len(hh)} ({int((hh.periodic == True).sum())} periodic)")
    inj = pd.DataFrame(inj_rows, columns=["kind", "amp", "width", "nights_in", "recovered", "tile"])
    inj.to_csv(os.path.join(out, "injections.csv"), index=False)
    cells = []
    for kind, amp, width in c8.GATE_CELLS:
        s = inj[(inj.kind == kind) & (inj.amp >= amp) & (inj.width >= width)]
        s2 = s[s.nights_in >= 2]                           # diagnostic only: events seen on >= 2 nights
        cells.append(dict(kind=kind, amp_min=amp, width_min=width, n=len(s), rate=float(s.recovered.mean()) if len(s) else None,
                          observable_frac=float((s.nights_in >= 2).mean()) if len(s) else None,
                          rate_if_observable=float(s2.recovered.mean()) if len(s2) else None))
    by_kind = {k: binned_rate(inj[inj.kind == k], "recovered", "amp", [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0]) for k in c8.KINDS}
    kt = pd.DataFrame(kn_rows)
    known_rate = float(kt.passed.sum() / max(kt.n.sum(), 1)) if len(kt) else 0.0
    fpr = fp / max(nc, 1)
    g = GATES[8]
    checks = dict(fpr=bool(fpr <= g["fpr_max"]),
                  injection=bool(all(c["rate"] is not None and c["rate"] >= g["inj_min"] for c in cells)),
                  known=bool(known_rate >= g["known_min"]))
    rep.update(thresholds={k: v for k, v in thr.items() if k != "table"}, fpr_sealed_constants=fpr, constants_sealed=nc,
               injection_gate_cells=cells, injection_by_kind_amp=by_kind, known=kn_rows, known_rate=known_rate,
               known_class_counts=cls_counts, gates={k: v for k, v in g.items()}, checks=checks)
    h = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame()
    return rep, h


def tiles_v3(man, n_dev=4, n_sealed=2):
    """Fresh tiles for the channel 8 version-3 re-pilot (13 Dec 2026): seed PILOT_SEED + 4, excluding every tile of
    every earlier pilot (first 7/8 pilot, 1b versions 1 and 2, the version-2 tiles of 7 and 8)."""
    import ch01b
    used = ({t["id"] for part in pilot_tiles(man) for t in part} | {t["id"] for t in ch01b.tiles_1b(man)}
            | {t["id"] for t in ch01b.tiles_1b_v2(man)} | {t["id"] for part in tiles_v2(man) for t in part})
    pool = sorted([t for t in man["search"] if 1e5 <= t.get("rows", 0) <= 4e5 and t["dec"] >= -25.0
                   and t["id"] not in used], key=lambda t: t["id"])
    rng = np.random.default_rng(PILOT_SEED + 4)
    pick = [pool[i] for i in rng.choice(len(pool), n_dev + n_sealed, replace=False)]
    return pick[:n_dev], pick[n_dev:]


def tiles_v2(man, n_dev=4, n_sealed=2):
    """Fresh tiles for the version-2 re-pilots of channels 7 and 8 (13 Dec 2026): same pool as common.pilot_tiles,
    seed PILOT_SEED + 2, excluding every tile of the first 7/8 pilot and of the channel 1b pilot."""
    import ch01b
    used = {t["id"] for part in pilot_tiles(man) for t in part} | {t["id"] for t in ch01b.tiles_1b(man)}
    pool = sorted([t for t in man["search"] if 1e5 <= t.get("rows", 0) <= 4e5 and t["dec"] >= -25.0
                   and t["id"] not in used], key=lambda t: t["id"])
    rng = np.random.default_rng(PILOT_SEED + 2)
    pick = [pool[i] for i in rng.choice(len(pool), n_dev + n_sealed, replace=False)]
    return pick[:n_dev], pick[n_dev:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--channel", required=True, choices=["1b", "7", "8"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--cache", default="cache"); ap.add_argument("--scratch", default="scratch")
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--budget-min", type=float, default=300)
    ap.add_argument("--phase", choices=["all", "dev", "sealed"], default="all", help="channel 7 only: dev part or sealed")
    ap.add_argument("--part", type=int, default=0); ap.add_argument("--dev-dir", default="dev7")
    a = ap.parse_args()
    for p in (a.out, a.cache, a.scratch):
        os.makedirs(p, exist_ok=True)
    man = json.load(open(os.path.join(ROOT, "results", "realsky1", "model", "manifest.json")))
    t0 = time.time()
    if a.channel == "1b":
        import ch01b
        tiles = ch01b.tiles_1b_v2(man)              # version 2 re-pilot (13 Dec 2026): fresh tiles
        json.dump(dict(sealed=tiles), open(os.path.join(a.out, "tiles.json"), "w"), indent=1)
        rep, hits = ch01b.run(a, tiles, a.cache, a.scratch, a.out)
    else:
        dev, sealed = tiles_v2(man) if a.channel == "7" else tiles_v3(man)   # 7: version-2 tiles; 8: version 3, fresh
        json.dump(dict(dev=dev, sealed=sealed), open(os.path.join(a.out, "tiles.json"), "w"), indent=1)
        if a.channel == "7" and a.phase == "dev":
            channel7_dev(a, dev, a.cache, a.scratch, a.out); return
        if a.channel == "7" and a.phase != "sealed":
            raise SystemExit("channel 7 runs as --phase dev (one job per dev tile) and then --phase sealed")
        rep, hits = (channel7 if a.channel == "7" else channel8)(a, dev, sealed, a.cache, a.scratch, a.out)
    rep["verdict"] = "PASS" if all(rep["checks"].values()) else "STOP"
    rep["fail_reasons"] = [k for k, v in rep["checks"].items() if not v]
    rep["minutes"] = round((time.time() - t0) / 60, 1)
    rep["n_hits_sealed_tiles"] = int(len(hits))
    if len(hits) and "u_state" in hits:
        rep["hits_by_state"] = {k: int(v) for k, v in hits.u_state.value_counts().items()}
    json.dump(rep, open(os.path.join(a.out, "pilot_report.json"), "w"), indent=1, default=float)
    if len(hits):
        cols = [c for c in hits.columns if c not in ("t", "m", "e")]
        hits[cols].to_csv(os.path.join(a.out, "candidates_raw.csv"), index=False)
        np.savez_compressed(os.path.join(a.out, "candidates_lc.npz"),
                            **{str(s): np.vstack([t, m, e]) for s, t, m, e in
                               zip(hits.source_id.values, hits.t.values, hits.m.values, hits.e.values)})
    log("verdict", rep["verdict"], rep["fail_reasons"])


if __name__ == "__main__":
    main()
