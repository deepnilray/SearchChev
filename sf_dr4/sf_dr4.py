"""Gaia DR4 selection function: the DR3 measurement of paper/mnras (section 'sf', 77 per cent) repeated with Gaia DR4
VARIABLE flags in place of DR3 flags. Plan and constants frozen in sf_dr4/FROZEN.md.

Same 280 partitions (freeze/denominator_tiles.json), same frozen detector output (branch sf-rerun, sfrerun.py rows:
identical stars, isolation, pre-filter, classifier gate det_clf), same SCoPe reference (branch scope-sf, any light curve
with vnv_xgb or vnv_dnn >= 0.8). Only the group label changes: a star is DR4-flagged if its best Gaia DR4 counterpart
(gaiadr4.dr3_neighbourhood, smallest angular_distance) has phot_variable_flag = 'VARIABLE'.
The detector does not read any Gaia variability flag, so its per-star output is the same as a re-run would give.

usage: python sf_dr4/sf_dr4.py --rows SFRERUN_DIR --scope SCOPESF_DIR --out OUT_DIR
  step 1 (dr4flags.csv, reused if present and complete), step 2 (tables).
TAP: ARI Heidelberg first, ESA Gaia archive on failure."""
import argparse
import glob
import io
import json
import os
import time

import numpy as np
import pandas as pd
import requests

TAPS = ["https://gaia.ari.uni-heidelberg.de/tap/sync", "https://gea.esac.esa.int/tap-server/tap/sync"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHUNK = 400
SEED, NBOOT, MINBIN = 20261128, 2000, 30
EDGES = {"amp_over_err": [5, 8, 12, 20, 1e9], "period": list(np.logspace(np.log10(0.05), np.log10(500), 9)),
         "amp": [0, 0.05, 0.1, 0.2, 0.4, 10], "G": [13, 14, 15, 16, 17, 18, 18.5]}
NONSTELLAR = ("AGN", "GALAXY")


def tap(query):
    last = None
    for k in range(6):
        url = TAPS[0] if k < 2 else TAPS[1]
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), timeout=900)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text), dtype=str, keep_default_na=False), url
            last = RuntimeError(f"HTTP {r.status_code} from {url}: {r.text[:200]!r}")
        except Exception as e:
            last = e
        time.sleep(10 * (k + 1))
    raise last


def dr4_flags(ids, path):
    """DR3 id -> best DR4 counterpart, its phot_variable_flag and best class. Every chunk must answer (no partial file)."""
    parts, used = [], {}
    for i in range(0, len(ids), CHUNK):
        chunk = ids[i:i + CHUNK]
        d, url = tap("SELECT n.dr3_source_id, n.source_id AS dr4_source_id, n.angular_distance, "
                     "g.phot_variable_flag, g.phot_variable_best_class FROM gaiadr4.dr3_neighbourhood AS n "
                     "JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id "
                     f"WHERE n.dr3_source_id IN ({','.join(map(str, chunk))})")
        used[url] = used.get(url, 0) + 1
        parts.append(d)
        print(f"  dr4 flags {min(i + CHUNK, len(ids))}/{len(ids)}", flush=True)
    N = pd.concat(parts, ignore_index=True)
    N["angular_distance"] = N.angular_distance.astype(float)
    N["dr3_source_id"] = N.dr3_source_id.astype("int64")
    n = N.groupby("dr3_source_id").size().rename("n_dr4_candidates")
    B = N.sort_values(["dr3_source_id", "angular_distance"]).drop_duplicates("dr3_source_id").set_index("dr3_source_id")
    B = B.join(n)
    out = pd.DataFrame(dict(source_id=ids)).set_index("source_id").join(B).reset_index()
    out["has_dr4"] = out.dr4_source_id.notna() & (out.dr4_source_id.astype(str) != "")
    out["dr4_variable"] = out.phot_variable_flag.fillna("") == "VARIABLE"
    out.to_csv(path, index=False)
    json.dump(dict(n=len(ids), tap_calls=used), open(path + ".meta.json", "w"))
    return out


def C_with_ci(f, q, tiles, boot):
    fc = f.groupby("tile").size().reindex(tiles, fill_value=0).values
    qc = q.groupby("tile").size().reindex(tiles, fill_value=0).values
    if fc.sum() + qc.sum() == 0:
        return (np.nan, np.nan, np.nan)
    c = fc.sum() / (fc.sum() + qc.sum())
    bs = [fc[i].sum() / max(fc[i].sum() + qc[i].sum(), 1) for i in boot]
    return (float(c), *map(float, np.percentile(bs, [2.5, 97.5])))


def measure(R, flag_col, tiles, boot):
    """R: detections (det_clf) with columns tile, sc, flag_col (bool) -> dict of totals and binned C."""
    F, Q = R[R[flag_col]], R[~R[flag_col]]
    ways = {"all": (F, Q), "sc": (F[F.sc], Q[Q.sc])}
    res = {}
    for w, (f, q) in ways.items():
        res[f"C_{w}"] = C_with_ci(f, q, tiles, boot)
        res[f"N_{w}"] = (int(len(f)), int(len(q)))
    rows = []
    for var, e in EDGES.items():
        for lo, hi in zip(e[:-1], e[1:]):
            r = dict(var=var, lo=lo, hi=hi)
            for w, (f, q) in ways.items():
                fb, qb = f[(f[var] >= lo) & (f[var] < hi)], q[(q[var] >= lo) & (q[var] < hi)]
                r[f"F_{w}"], r[f"Q_{w}"] = len(fb), len(qb)
                r[f"C_{w}"], r[f"lo_{w}"], r[f"hi_{w}"] = C_with_ci(fb, qb, tiles, boot) if len(fb) + len(qb) >= MINBIN else (np.nan,) * 3
            rows.append(r)
    return res, pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", required=True)
    ap.add_argument("--scope", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tiles = sorted(set(str(t) for t in json.load(open(os.path.join(ROOT, "freeze", "denominator_tiles.json")))))
    assert len(tiles) == 280, len(tiles)
    R = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.rows, "shard*", "sf_rows.csv")))], ignore_index=True)
    done = set()
    for f in glob.glob(os.path.join(a.rows, "shard*", "sf_state.json")):
        done |= set(map(str, json.load(open(f))["done"]))
    assert set(tiles) <= done, f"sf-rerun incomplete: {len(set(tiles) - done)} partitions missing"
    R["tile"] = R.tile.astype(str)
    for c in ("amp", "period", "amp_over_err", "G", "score"):
        R[c] = R[c].astype(float)
    R = R[R.det_clf.astype(bool)].drop_duplicates(["group", "source_id"])
    assert not R.source_id.duplicated().any(), "a star in both groups"
    # SCoPe reference (identical to paper/v2/scope_sf.py)
    fs = sorted(glob.glob(os.path.join(a.scope, "idx_*.parquet")))
    assert len(fs) == 24, len(fs)
    S = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    S["hi"] = (S.vnv_xgb >= 0.8) | (S.vnv_dnn >= 0.8)
    vs = set(S[S.hi].gaia_id)
    R["sc"] = R.source_id.isin(vs)
    # step 1: DR4 flags for every detected star
    p = os.path.join(a.out, "dr4flags.csv")
    ids = sorted(int(x) for x in R.source_id.unique())
    Fl = pd.read_csv(p) if os.path.exists(p) else None
    if Fl is None or set(Fl.source_id) != set(ids):
        Fl = dr4_flags(ids, p)
    Fl = Fl.set_index("source_id")
    R["dr3_flagged"] = R.group == "flagged"
    R["has_dr4"] = R.source_id.map(Fl.has_dr4).astype(bool)
    R["dr4_flagged"] = R.source_id.map(Fl.dr4_variable).astype(bool)
    R["dr4_class"] = R.source_id.map(Fl.phot_variable_best_class).fillna("").astype(str)
    # non-stellar removal: DR3 class (as in the DR3 measurement) and, for the DR4 labels, the DR4 best class as well
    dr3_ns = R.gaia_class.fillna("").isin(NONSTELLAR)
    dr4_ns = R.dr4_class.str.upper().str.contains("AGN|GALAX", regex=True)
    rng = np.random.default_rng(SEED)
    boot = [rng.integers(0, len(tiles), len(tiles)) for _ in range(NBOOT)]
    out, bins = {}, []
    variants = {
        "dr3_control": (R[~(dr3_ns & R.dr3_flagged)], "dr3_flagged"),            # must reproduce the paper (77 per cent)
        "dr4": (R[~dr3_ns & ~dr4_ns], "dr4_flagged"),                             # headline
        "dr4_matched_only": (R[~dr3_ns & ~dr4_ns & R.has_dr4], "dr4_flagged"),     # stars with a DR4 counterpart only
        "dr3_or_dr4": (R[~dr3_ns & ~dr4_ns].assign(either=lambda d: d.dr3_flagged | d.dr4_flagged), "either"),
    }
    for name, (D, col) in variants.items():
        res, B = measure(D, col, tiles, boot)
        out[name] = res
        bins.append(B.assign(variant=name))
    X = R[~dr3_ns & ~dr4_ns]
    out["transitions"] = {f"dr3_{a}_dr4_{b}": int(((X.dr3_flagged == a) & (X.dr4_flagged == b)).sum())
                          for a in (True, False) for b in (True, False)}
    out["transitions_scope"] = {f"dr3_{a}_dr4_{b}": int(((X.dr3_flagged == a) & (X.dr4_flagged == b) & X.sc).sum())
                                for a in (True, False) for b in (True, False)}
    out["n_detections"], out["n_no_dr4_counterpart"] = int(len(R)), int((~R.has_dr4).sum())
    json.dump(out, open(os.path.join(a.out, "sf_dr4_summary.json"), "w"), indent=1, default=float)
    pd.concat(bins, ignore_index=True).to_csv(os.path.join(a.out, "sf_dr4_bins.csv"), index=False)
    for k in variants:
        c = out[k]["C_sc"]
        print(f"{k:18s} C_sc = {100 * c[0]:.1f} % ({100 * c[1]:.1f}-{100 * c[2]:.1f}), N = {out[k]['N_sc']}; "
              f"C_all = {100 * out[k]['C_all'][0]:.1f} %", flush=True)


if __name__ == "__main__":
    main()
