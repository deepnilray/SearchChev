"""Channel 2 (plane) pilot: one job per partition, then one aggregate job with the pass/stop gate.

    python plane/pilot.py tiles  --cache C --out O                 # writes O/pilot_tiles.json (20 partitions, seeded)
    python plane/pilot.py tile   --index K --cache C --scratch S --out O --workers 4 --budget-min 300
    python plane/pilot.py gate   --parts DIR --out O                # pilot_report.json with the verdict

Frozen detector: channel 1's (exhaustive/ch01b.py loads results/realsky1/model and checks it). Hits that the
contamination test calls BLEND_DR4 or BLEND_ZTF are rejected; every other hit goes forward to prior-art with its label,
so the false-alarm rate and the recoveries count all forwarded hits (CLEAN-only figures are reported beside them). Gates: plane/PILOT_GATES.md, fixed before data.
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
for p in (HERE, ROOT, os.path.join(ROOT, "exhaustive")):
    if p not in sys.path:
        sys.path.insert(0, p)
import plane as PL

GATE = dict(fpr_max=0.005, min_constants=2000, fpr_min_processed=100,
            inj_min=0.5, inj_cell="semi-amplitude >= 0.05 mag and period 0.05-20 d", inj_min_n=200, inj_min_processed=100,
            vsx_min=0.5, vsx_min_processed=100)
CAP_TARGETS, CAP_CONST, CAP_KNOWN, N_INJ = 1500, 600, 300, 150
SEED = PL.PILOT_SEED


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def lc_frame(rows, owned, z):
    """Attach the owned ZTF light curve (t, m, e) to Gaia rows."""
    zi = [owned[int(s)] for s in rows.source_id.values]
    return rows.assign(zi=zi, t=[z.t.iat[i] for i in zi], m=[z.m.iat[i] for i in zi], e=[z.e.iat[i] for i in zi])


def run_tile(a, tile):
    import realsky as R, ch01b as B
    rng = np.random.default_rng(SEED + int(tile["npix"]) + 1000 * int(tile["order"]))
    t0 = time.time(); budget = a.budget_min * 60
    fz = B.load_frozen()
    z = R.ztf_tile(tile, a.scratch); g = PL.gaia_field(tile, a.cache)
    owned = PL.assign_owners(z, g)
    g = g.assign(interior=PL.interior(g.ra.values, g.dec.values, int(tile["order"]), int(tile["npix"])))
    log(f"tile {tile['id']}: ZTF {len(z)}, Gaia {len(g)}, owners {len(owned)}")
    gi = g[g.interior]                                # stars within EDGE_ARCSEC of the partition edge are left out
    allowned = lc_frame(gi[gi.source_id.isin(list(owned)) & gi.G.between(*PL.G_TARGET)], owned, z)
    tg = lc_frame(PL.target_rows(gi, owned), owned, z)
    cst = tg[tg.flag == "NON_VARIABLE"]
    # known sets: VSX periodic stars owned by a G 13-18.5 source; DR4 VARIABLE stars of ZTF-visible classes
    from dasch.catalogs import vsx_cone             # namespace package under the repo root
    vsx = PL.vsx_periodic(vsx_cone(tile["ra"], tile["dec"], PL.tile_radius_deg(tile["order"])))
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    kv = allowned.iloc[:0].assign(vsx_period=[], vsx_type=[])
    if len(vsx) and len(allowned):
        ca = SkyCoord(allowned.ra.values * u.deg, allowned.dec.values * u.deg)
        cv = SkyCoord(vsx.ra.values * u.deg, vsx.dec.values * u.deg)
        i, s, _ = cv.match_to_catalog_sky(ca)
        ok = s.arcsec <= PL.MATCH_ARCSEC
        kv = allowned.iloc[i[ok]].assign(vsx_period=pd.to_numeric(vsx.Period.values[ok], errors="coerce"),
                                         vsx_type=vsx.Type.astype(str).values[ok]).drop_duplicates("source_id")
    kd = allowned[(allowned.flag == "VARIABLE") & allowned.best_class_name.isin({c.upper() for c in R.ZTF_VISIBLE})]
    share = lambda f: time.time() + f * max(budget - (time.time() - t0), 0)
    res = {}
    with Pool(a.workers, initializer=B._init, initargs=(B.MODEL,)) as pool:
        res["const"] = B.detect(cst, pool, fz["cut"], CAP_CONST, rng, share(0.15))
        res["vsx"] = B.detect(kv, pool, fz["cut"], CAP_KNOWN, rng, share(0.15))
        res["dr4known"] = B.detect(kd, pool, fz["cut"], CAP_KNOWN, rng, share(0.1))
        pick = cst.iloc[rng.choice(len(cst), min(N_INJ, len(cst)), replace=False)] if len(cst) else cst
        inj, jobs = [], []
        for row in pick.itertuples():
            m2, p = B.inject_sine(row.t, row.m, rng)
            p.update(source_id=int(row.source_id), cheap=bool(R.cheap_stats(row.t, m2, row.e) >= fz["cut"]))
            inj.append(p); jobs.append((row.t, m2, row.e))
        out = B.batched(pool, [j for j, p in zip(jobs, inj) if p["cheap"]], share(0.25))
        k = 0
        for p, jb in zip(inj, jobs):
            p["processed"] = not p["cheap"] or k < len(out)
            if p["cheap"] and k < len(out):
                r = out[k]; k += 1
                p.update(hit=bool(r["hit"]), found_period=float(r.get("period", np.nan)), stage=r.get("stage"))
            else:
                p.update(hit=False, found_period=np.nan, stage="cheap" if not p["cheap"] else "not_processed")
            p["lc"] = jb
        res["targets"] = B.detect(tg, pool, fz["cut"], CAP_TARGETS, rng, share(0.75))
    # contamination test on every hit: gather the neighbours that can explain, read DR4 epoch photometry once
    hits = []
    for kind in ("const", "vsx", "dr4known", "targets"):
        pr = res[kind][2]
        for row in pr[pr.hit].itertuples():
            hits.append((kind, row, (row.t, row.m, row.e), float(row.period)))
    for p in inj:
        if p["hit"]:
            row = pick[pick.source_id == p["source_id"]].iloc[0]
            hits.append(("inj", row, p["lc"], p["found_period"]))
    need_ids = set()
    for _, row, lc, per in hits:
        nb = PL.explaining(row, lc, per, g)[0]
        need_ids |= set(nb[nb.explains].source_id.astype(int)) if len(nb) else set()
    log(f"  {len(hits)} detector hits; {len(need_ids)} neighbours need DR4 epoch photometry")
    # epoch files: whatever time is left, less 10 minutes for the verdicts and writing; the rest are CONTAM_UNVERIFIED
    deadline = t0 + budget - 600
    epoch, epoch_err = PL.prefetch_epoch(need_ids, a.cache, deadline=deadline) if need_ids else ({}, {})
    verdict = {}
    for kind, row, lc, per in hits:
        c = PL.contamination(row, lc, per, g, owned, z, epoch, epoch_err)
        verdict[(kind, int(row.source_id))] = c
    # per-tile counts
    def counts(kind, period_col=None):
        n, nc, pr = res[kind]
        rows = []
        for row in pr.itertuples():
            c = verdict.get((kind, int(row.source_id)))
            v = c["verdict"] if (row.hit and c) else ("NO_HIT" if not row.hit else "MISSING")
            rows.append(dict(stage=row.stage, period=float(row.period) if row.hit else np.nan,
                             contam=v, n_explain=(c["n_explain"] if c else None), G=float(row.G),
                             true_period=(float(getattr(row, period_col)) if period_col else np.nan),
                             vsx_type=(str(getattr(row, "vsx_type")) if period_col else "")))
        return dict(n=int(n), n_cheap=int(nc), rows=rows)
    part = dict(tile=tile, version=PL.VERSION, n_ztf=int(len(z)), n_gaia=int(len(g)), n_owners=len(owned),
                const=counts("const"), vsx=counts("vsx", "vsx_period"), dr4known=counts("dr4known"),
                targets=counts("targets"),
                injections=[{k: v for k, v in p.items() if k not in ("lc", "source_id")} |
                            dict(contam=(verdict[("inj", p["source_id"])]["verdict"] if p["hit"] else "NO_HIT"))
                            for p in inj],
                epoch_lookups=dict(asked=len(need_ids), found=sum(v is not None for v in epoch.values()),
                                   errors=len(epoch_err)),
                minutes=round((time.time() - t0) / 60, 1))
    # part json holds no source ids; star-level candidate details go to a separate file, sealed before upload
    cand = [dict(source_id=int(r.source_id), ra=float(r.ra), dec=float(r.dec), G=float(r.G), period=float(per),
                 **{k: v for k, v in verdict[("targets", int(r.source_id))].items() if k != "details"},
                 details=json.dumps(verdict[("targets", int(r.source_id))]["details"]))
            for kind, r, lc, per in hits if kind == "targets"]
    return part, pd.DataFrame(cand)


def rate(n, n_cheap, rows, ok):
    """cheap-cut pass fraction x success fraction among processed survivors (None when not measurable)."""
    if n == 0:
        return None
    if n_cheap == 0:
        return 0.0
    if not rows:
        return None
    return n_cheap / n * float(np.mean([ok(r) for r in rows]))


def gate(parts):
    """Pilot report from all per-tile parts."""
    clean = lambda r: r["contam"] == "CLEAN"
    fwd = lambda r: r["contam"] not in ("NO_HIT", "BLEND_DR4", "BLEND_ZTF")   # goes on to prior-art
    def pooled(key, ok):
        num = den = proc = 0; undefined = False
        for p in parts:
            x = rate(p[key]["n"], p[key]["n_cheap"], p[key]["rows"], ok)
            if x is None:
                undefined |= p[key]["n"] > 0
            else:
                num += x * p[key]["n"]; den += p[key]["n"]
            proc += len(p[key]["rows"])
        return (num / den if den else None), undefined, proc, den
    fpr, f_und, f_proc, f_n = pooled("const", fwd)
    fpr_clean = pooled("const", clean)[0]
    f_eval = sum((p["const"]["n"] - p["const"]["n_cheap"]) + len(p["const"]["rows"]) for p in parts)
    vsx_rate, v_und, v_proc, _ = pooled("vsx", lambda r: fwd(r) and PL.period_match(r["period"], r["true_period"]))
    vsx_clean = pooled("vsx", lambda r: clean(r) and PL.period_match(r["period"], r["true_period"]))[0]
    vsx_any, _, _, _ = pooled("vsx", fwd)
    dr4_rate, _, d_proc, _ = pooled("dr4known", fwd)
    inj = pd.DataFrame([r for p in parts for r in p["injections"]])
    if len(inj):
        inj["ok"] = (inj.hit.astype(bool) & ~inj.contam.isin(["NO_HIT", "BLEND_DR4", "BLEND_ZTF"]).to_numpy()
                     & np.array([PL.period_match(f, t) for f, t in zip(inj.found_period, inj.inj_period)], bool))
        inj["cheap"] = inj.cheap.astype(bool); inj["processed"] = inj.processed.astype(bool)
    def inj_rate(d):
        if len(d) == 0 or not d.cheap.any():
            return (None if len(d) == 0 else 0.0), 0
        pr = d[d.cheap & d.processed]
        return (float(d.cheap.mean() * pr.ok.mean()) if len(pr) else None), int(len(pr))
    cell = inj[(inj.inj_amp >= 0.05) & (inj.inj_period <= 20)] if len(inj) else inj
    c_rate, c_proc = inj_rate(cell)
    binned = lambda col, edges: [dict(lo=lo, hi=hi, n=int(((inj[col] >= lo) & (inj[col] < hi)).sum()),
                                      rate=inj_rate(inj[(inj[col] >= lo) & (inj[col] < hi)])[0]) for lo, hi in zip(edges[:-1], edges[1:])]
    checks = dict(
        fpr=bool(fpr is not None and not f_und and fpr <= GATE["fpr_max"] and f_eval >= GATE["min_constants"]
                 and f_proc >= GATE["fpr_min_processed"]),
        injection=bool(c_rate is not None and c_rate >= GATE["inj_min"] and len(cell) >= GATE["inj_min_n"]
                       and c_proc >= GATE["inj_min_processed"]),
        vsx=bool(vsx_rate is not None and not v_und and vsx_rate >= GATE["vsx_min"] and v_proc >= GATE["vsx_min_processed"]))
    tg_v = pd.Series([r["contam"] for p in parts for r in p["targets"]["rows"] if r["contam"] != "NO_HIT"])
    vsx_lost = pd.Series([r["contam"] for p in parts for r in p["vsx"]["rows"] if r["contam"] not in ("NO_HIT", "CLEAN")])
    rep = dict(channel=2, region="plane", version=PL.VERSION, gates=GATE, tiles=[p["tile"]["id"] for p in parts],
               fpr_constants=fpr, fpr_constants_clean_only=fpr_clean, constants_evaluated=f_eval,
               constants_processed=f_proc, vsx_rate_at_period=vsx_rate, vsx_rate_at_period_clean_only=vsx_clean, vsx_rate_any_period=vsx_any, vsx_processed=v_proc,
               dr4_known_rate=dr4_rate, dr4_known_processed=d_proc,
               injection_gate_cell=dict(n=int(len(cell)), processed=c_proc, rate=c_rate),
               injection_by_amp=binned("inj_amp", [0.01, 0.03, 0.05, 0.1, 0.3]) if len(inj) else [],
               injection_by_period=binned("inj_period", [0.05, 0.3, 1, 5, 20, 50]) if len(inj) else [],
               target_hit_verdicts={k: int(v) for k, v in tg_v.value_counts().items()},
               vsx_hits_lost_to_contamination={k: int(v) for k, v in vsx_lost.value_counts().items()},
               epoch_lookups={k: sum(p["epoch_lookups"][k] for p in parts) for k in ("asked", "found", "errors")},
               targets_searched=sum(p["targets"]["n"] for p in parts), checks=checks)
    rep["verdict"] = "PASS" if all(checks.values()) else "STOP"
    rep["fail_reasons"] = [k for k, v in checks.items() if not v]
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["tiles", "tile", "gate"])
    ap.add_argument("--cache", default="cache"); ap.add_argument("--scratch", default="scratch")
    ap.add_argument("--out", default="out"); ap.add_argument("--parts", default="parts")
    ap.add_argument("--index", type=int, default=0); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--budget-min", type=float, default=300)
    a = ap.parse_args()
    for d in (a.cache, a.scratch, a.out):
        os.makedirs(d, exist_ok=True)
    if a.cmd == "tiles":
        import realsky as R
        tiles = PL.pilot_tiles(PL.plane_tiles(R.partition_info(a.cache)))
        json.dump(tiles, open(os.path.join(a.out, "pilot_tiles.json"), "w"), indent=1)
        print(json.dumps([t["id"] for t in tiles]))
    elif a.cmd == "tile":
        tile = json.load(open(os.path.join(a.out, "pilot_tiles.json")))[a.index]
        part, cand = run_tile(a, tile)
        json.dump(part, open(os.path.join(a.out, f"part_{a.index:02d}.json"), "w"), default=float)
        cand.to_csv(os.path.join(a.out, f"candidates_raw_{a.index:02d}.csv"), index=False)
        log("done", part["minutes"], "min")
    else:
        import glob
        parts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(a.parts, "part_*.json")))]
        rep = gate(parts); rep["n_parts"] = len(parts)
        if len(parts) < PL.N_PILOT:
            rep["verdict"] = "STOP"; rep["fail_reasons"] = rep["fail_reasons"] + [f"only {len(parts)} of {PL.N_PILOT} tiles"]
        json.dump(rep, open(os.path.join(a.out, "pilot_report.json"), "w"), indent=1, default=float)
        print(json.dumps({k: rep[k] for k in ("verdict", "fail_reasons", "fpr_constants", "vsx_rate_at_period",
                                              "injection_gate_cell")}, default=float))


if __name__ == "__main__":
    main()
