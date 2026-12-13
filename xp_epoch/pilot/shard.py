"""Pilot stage 2 (one runner per shard). Pilot 3: before testing, every star's spectra have the same-scan residuals of
up to N_REF non-variable reference stars in the same row group subtracted (common.scan_correction).
For the row groups of this shard, pick constant stars matched to each Be star
in the same row group (same sky patch), compute per-source statistics, and inject synthetic emission lines into the
matched constants. Outputs in work/shardK/ (rewritten after every batch so a killed job keeps its work):
  stats.parquet   per-source statistics under random keys; no source ids, no spectra, G and BP-RP to 0.1 mag
  inject.parquet  statistics of the injected copies of the matched constants
  ratio.parquet   anonymous Be / matched-constant mean-spectrum ratios (no keys), for locating H-alpha
  idmap.csv       key -> source_id, sealed by the workflow before upload"""
import os, sys, time, json, secrets
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from common import (tap, read_rg, _fs, source_arrays, stats, inject_line, ref_residuals, scan_correction, NS,
                    WINDOWS)

K, N = int(sys.argv[1]), int(sys.argv[2])
BUDGET = float(os.environ.get("BUDGET_MIN", "300")) * 60; T0 = time.time()
OUT = f"work/shard{K}"; os.makedirs(OUT, exist_ok=True)
POOL_PER_RG = 10
N_REF = 300                                  # reference stars per row group for the scan correction
K0S = list(range(NS, NS + 30)) + list(range(NS + 30, 2 * NS - 2, 3))   # every RP sample at the blue end, every 3rd after
AMPS = [0.03, 0.1, 0.3, 1.0, 3.0]          # line flux in units of the local continuum flux per sample
rng = np.random.default_rng(1000 + K)

be = pd.read_csv("work/be_targets.csv")
be_all = set(pd.read_csv("work/be_all_ids.csv")["source_id"].astype("int64")) | set(be["source_id"].astype("int64"))
groups = sorted(be.groupby(["file", "rg"]).groups.keys())
mine = [g for i, g in enumerate(groups) if i % N == K]
lim = be.groupby(["file", "rg"])[["rg_min", "rg_max"]].first()
print(f"shard {K}/{N}: {len(mine)} row groups", flush=True)

GCOLS = ("g.source_id, g.phot_g_mean_mag, g.bp_rp, g.phot_variable_flag, a.phot_bp_n_obs, a.phot_bp_n_blended_transits")
def gaia_for(gs, maxwait):
    cond = " OR ".join(f"(g.source_id BETWEEN {int(lim.loc[g, 'rg_min'])} AND {int(lim.loc[g, 'rg_max'])})" for g in gs)
    return tap(f"SELECT {GCOLS} FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_photometry AS a "
               f"ON a.source_id = g.source_id WHERE ({cond}) AND g.phot_g_mean_mag < 15", maxwait=maxwait, tries=2)

fs = _fs()
srows, irows, prows, idmap = [], [], [], []
log = {"rg_done": 0, "rg_failed": 0, "be_no_data": 0, "be_unmatched": 0, "be_used": 0, "matched": 0, "pool": 0, "ref_stars": 0, "no_ref_cover": 0}
def row(role, sid, g, st, half=None):
    key = secrets.token_hex(8)
    idmap.append((key, int(sid), role))
    return dict(key=key, role=role, G=round(float(g.phot_g_mean_mag), 1), bp_rp=round(float(g.bp_rp), 1),
                crowd=round(float(g.crowd) * 20) / 20, variable=str(g.phot_variable_flag).upper() == "VARIABLE",
                shape75=st["shape75"], flux_R=st["flux_R"], colour_R=st["colour_R"], R=st["R"].astype("float32"),
                T=st["T"].astype("float32"))

def save():
    pd.DataFrame(srows).to_parquet(f"{OUT}/stats.parquet")
    pd.DataFrame(irows).to_parquet(f"{OUT}/inject.parquet")
    pd.DataFrame(prows).to_parquet(f"{OUT}/ratio.parquet")
    pd.DataFrame(idmap, columns=["key", "source_id", "role"]).to_csv(f"{OUT}/idmap.csv", index=False)
    json.dump(dict(log, rg_total=len(mine), seconds=round(time.time() - T0)), open(f"{OUT}/shard_log.json", "w"))

def fetch(g):
    try: return read_rg(g[0], int(g[1]), fs=fs)
    except Exception as e: print("read failed", g, e, flush=True); return None

def references(by, cands):
    """stacked residual spectra of up to N_REF reference stars (non-Be, not VARIABLE, crowding < 0.5)."""
    cands = cands[cands.crowd < 0.5]
    cands = cands.sample(min(N_REF, len(cands)), random_state=int(rng.integers(1 << 31)))
    ts, rs, cs, os_ = [], [], [], []
    for sid, col in zip(cands.source_id, cands.bp_rp):
        arr = source_arrays(by[sid])
        rr = ref_residuals(arr) if arr is not None else None
        if rr is None: continue
        ts.append(rr[0]); rs.append(rr[1]); cs.append(np.full(len(rr[0]), col)); os_.append(np.full(len(rr[0]), sid))
    if not ts: return np.zeros(0), np.zeros((0, 2 * NS)), np.zeros(0), np.zeros(0, "int64"), 0
    return np.concatenate(ts), np.vstack(rs), np.concatenate(cs), np.concatenate(os_).astype("int64"), len(ts)

def get_stats(by, sid, colour, ref):
    """(arrays, correction, statistics) for one source, with the same-scan correction from ref applied."""
    arr = source_arrays(by[sid]) if sid in by else None
    if arr is None: return None, None, None
    corr = scan_correction(arr[0], *ref[:4], colour, sid)
    st = stats(*arr, corr=corr)
    if st is None and stats(*arr) is not None: log["no_ref_cover"] += 1   # lost only for want of references
    return arr, corr, st

BATCH = 20
batches = [mine[i:i + BATCH] for i in range(0, len(mine), BATCH)]
ex = ThreadPoolExecutor(2)
for bi, gs in enumerate(batches):
    left = BUDGET - (time.time() - T0)
    if left < 20 * 60: print("time budget reached", flush=True); break
    try: gaia = gaia_for(gs, maxwait=min(1200, left / 4))
    except Exception as e: print("TAP failed for batch", bi, e, flush=True); log["rg_failed"] += len(gs); continue
    gaia["source_id"] = gaia["source_id"].astype("int64")
    gaia["crowd"] = (gaia["phot_bp_n_blended_transits"].fillna(0) / gaia["phot_bp_n_obs"]).clip(0, 1)
    gaia = gaia.dropna(subset=["bp_rp", "phot_g_mean_mag", "crowd"]).drop_duplicates("source_id").set_index("source_id", drop=False)
    futs = [ex.submit(fetch, g) for g in gs[:2]]
    for j, g in enumerate(gs):
        if j + 2 < len(gs): futs.append(ex.submit(fetch, gs[j + 2]))
        d = futs[j].result()
        if d is None: log["rg_failed"] += 1; continue
        d["source_id"] = d["source_id"].astype("int64")
        by = dict(tuple(d.groupby("source_id")))
        a, b = int(lim.loc[g, "rg_min"]), int(lim.loc[g, "rg_max"])
        here = gaia[(gaia.source_id > a) & (gaia.source_id < b)]          # boundary sources may be split: left out
        pool = here[~here.source_id.isin(be_all) & (here.phot_variable_flag.astype(str).str.upper() != "VARIABLE")
                    & here.source_id.isin(list(by))]
        ref = references(by, pool); log["ref_stars"] += ref[4]
        used = set()
        for sid in be[(be.file == g[0]) & (be.rg == g[1])]["source_id"].astype("int64"):
            if sid not in here.index: log["be_no_data"] += 1; continue
            gb = here.loc[sid]
            _, _, st = get_stats(by, sid, float(gb.bp_rp), ref)
            if st is None: log["be_no_data"] += 1; continue
            rb = row("be", sid, gb, st); srows.append(rb); log["be_used"] += 1
            # matched constant: nearest unused pool star in (G, BP-RP, crowding), within tolerance
            cand = pool[~pool.source_id.isin(used)]
            dist = (((cand.phot_g_mean_mag - gb.phot_g_mean_mag) / 0.3) ** 2 + ((cand.bp_rp - gb.bp_rp) / 0.1) ** 2
                    + ((cand.crowd - gb.crowd) / 0.1) ** 2).sort_values()
            matched = False
            for csid in dist.index[:5]:
                if not dist[csid] <= 9: break
                arr, corr, stc = get_stats(by, csid, float(pool.loc[csid, "bp_rp"]), ref)
                if stc is None: continue
                used.add(csid); r = row("matched", csid, pool.loc[csid], stc); r["pair"] = rb["key"]; srows.append(r)
                prows.append(dict(be_half=int(rb["key"][-1], 16) % 2,
                                  ratio=np.round(st["mean_spec"] / stc["mean_spec"] - 1, 3).astype("float32")))
                t, F, E, M, C = arr
                for k0 in K0S:
                    w = [i for i, (lo_, hi_) in enumerate(WINDOWS) if lo_ <= k0 < hi_]
                    for amp in AMPS:
                        F2, E2 = inject_line(t, F, E, M, k0, amp, rng=rng)
                        si = stats(t, F2, E2, M, C, corr)
                        if si is None: continue
                        irows.append(dict(key=r["key"], k0=k0, amp=amp, shape75=si["shape75"],
                                          R=np.array([si["R"][i] for i in w], "float32"),
                                          T=np.array([si["T"][i] for i in w], "float32"), win=np.array(w, "int16")))
                matched = True; log["matched"] += 1
                break
            if not matched: log["be_unmatched"] += 1
        # extra constants for the noise model
        rest = pool[~pool.source_id.isin(used)]
        for csid in rest.sample(min(POOL_PER_RG, len(rest)), random_state=int(rng.integers(1 << 31))).source_id:
            _, _, stc = get_stats(by, csid, float(rest.loc[csid, "bp_rp"]), ref)
            if stc is not None: srows.append(row("pool", csid, rest.loc[csid], stc)); log["pool"] += 1
        log["rg_done"] += 1
        del d, by
    save()
    print(f"batch {bi + 1}/{len(batches)} done; {log}; {time.time() - T0:.0f}s", flush=True)
ex.shutdown(wait=False, cancel_futures=True)
save(); print(json.dumps(log), flush=True)
