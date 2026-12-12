"""Prepare the Gaia DR4 real-sky search hits (branch realsky-dr4-results) for the prior-art check (12 Dec 2026).

1. Decrypt every shards/**/dossier.csv(.age) of a checkout of realsky-dr4-results (--results DIR) with the age key in
   AGE_KEY_FILE and keep the PASS rows (their source_id is a Gaia DR4 id).
2. Map each DR4 id to a Gaia DR3 id with gaiadr4.dr3_neighbourhood: the row with the smallest angular_distance.
   Stars without a neighbourhood row keep dr3_source_id empty (has_dr3 = False).
3. Neighbour test for hits from runs with id <= 47566607167 (before the neighbour fix): the star is rejected if any OTHER
   Gaia DR4 source with phot_variable_flag = 'VARIABLE' lies within 2 arcsec of it.
TAP: ARI Heidelberg first; on any failure the ESA Gaia archive.
Outputs (--out-dir, default priorart/):
   dr4hits_raw.csv     every PASS row, both ids, mapping and neighbour-test columns (to be sealed with seal.py)
   in_dr4hits.csv      survivors, input of run_check.py: source_id (DR3 id; the DR4 id when there is no DR3 match),
                       dr4_source_id, has_dr3, ra, dec, period_d
   ../zvar/in_dr4hits.csv  same stars for zvar.yml (source_id, ra, dec, period_d, radius_arcsec = 10)
usage: AGE_KEY_FILE=... python priorart/prep_dr4hits.py --results ../rs"""
import argparse
import glob
import io
import os
import time

import pandas as pd
import requests

ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
FIX_RUN = 47566607167          # runs with id <= this predate the neighbour fix
NEIGH_ARCSEC = 2.0
HERE = os.path.dirname(os.path.abspath(__file__))
_used = {}


def tap(query):
    """CSV TAP sync query, ARI first then ESA; raises if neither answers with a table."""
    last = None
    for url in (ARI, ESA):
        for k in range(3):
            try:
                r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), timeout=600)
                if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                    _used[url] = _used.get(url, 0) + 1
                    return pd.read_csv(io.StringIO(r.text), dtype=str)
                last = RuntimeError(f"HTTP {r.status_code} from {url}: {r.text[:200]!r}")
            except Exception as e:
                last = e
            time.sleep(5 * (k + 1))
    raise last


def dossiers(results, key_file):
    import pyrage
    ids = [pyrage.x25519.Identity.from_str(l.strip()) for l in open(key_file) if l.startswith("AGE-SECRET-KEY")]
    parts = []
    for f in sorted(glob.glob(os.path.join(results, "shards", "**", "dossier.csv*"), recursive=True)):
        raw = open(f, "rb").read()
        txt = pyrage.decrypt(raw, ids).decode() if f.endswith(".age") else raw.decode()
        d = pd.read_csv(io.StringIO(txt), dtype={"source_id": str})
        d["dossier"] = os.path.relpath(f, results)
        parts.append(d)
    D = pd.concat(parts, ignore_index=True)
    D = D[D.verdict == "PASS"].copy()
    D["run_id"] = D.dossier.str.extract(r"run(\d+)")[0].astype("int64")
    D = D.rename(columns={"source_id": "dr4_source_id"})
    if D.dr4_source_id.duplicated().any():          # the same star in two dossiers: keep the latest run
        D = D.sort_values("run_id").drop_duplicates("dr4_source_id", keep="last")
    return D.reset_index(drop=True)


def map_dr3(dr4_ids):
    rows = []
    for i in range(0, len(dr4_ids), 300):
        chunk = dr4_ids[i:i + 300]
        rows.append(tap("SELECT source_id, dr3_source_id, angular_distance, magnitude_difference FROM gaiadr4.dr3_neighbourhood "
                        f"WHERE source_id IN ({','.join(chunk)})"))
    N = pd.concat(rows, ignore_index=True)
    N["angular_distance"] = N.angular_distance.astype(float)
    n_cand = N.groupby("source_id").size()
    best = N.sort_values(["source_id", "angular_distance"]).drop_duplicates("source_id")
    best = best.set_index("source_id")
    return best, n_cand


def neighbour_test(r):
    q = ("SELECT source_id, phot_variable_flag, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
         "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad}))"
         ).format(ra=float(r.ra), dec=float(r.dec), rad=NEIGH_ARCSEC / 3600)
    d = tap(q)
    other = d[d.source_id != str(r.dr4_source_id)]
    var = other[other.phot_variable_flag.fillna("") == "VARIABLE"]
    self_found = bool((d.source_id == str(r.dr4_source_id)).any())
    return len(other), len(var), ";".join(var.source_id), self_found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--out-dir", default=HERE)
    a = ap.parse_args()
    D = dossiers(a.results, os.environ["AGE_KEY_FILE"])
    best, n_cand = map_dr3(list(D.dr4_source_id))
    D["dr3_source_id"] = D.dr4_source_id.map(best.dr3_source_id)
    D["dr3_angular_distance_mas"] = D.dr4_source_id.map(best.angular_distance)
    D["dr3_magnitude_difference"] = D.dr4_source_id.map(best.magnitude_difference)
    D["dr3_n_candidates"] = D.dr4_source_id.map(n_cand).fillna(0).astype(int)
    D["has_dr3"] = D.dr3_source_id.notna()
    D["prefix_run"] = D.run_id <= FIX_RUN
    res = {i: neighbour_test(r) for i, r in D[D.prefix_run].iterrows()}
    D["n_dr4_within_2as"] = D.index.map(lambda i: res[i][0] if i in res else None)
    D["n_dr4_variable_within_2as"] = D.index.map(lambda i: res[i][1] if i in res else None)
    D["dr4_variable_neighbours"] = D.index.map(lambda i: res[i][2] if i in res else "")
    D["self_in_cone"] = D.index.map(lambda i: res[i][3] if i in res else None)
    D["neighbour_reject"] = D.index.map(lambda i: bool(res[i][1] > 0) if i in res else False)
    D.to_csv(os.path.join(a.out_dir, "dr4hits_raw.csv"), index=False)
    K = D[~D.neighbour_reject]
    if K.dr3_source_id.where(K.has_dr3).dropna().duplicated().any():
        raise SystemExit("two DR4 hits map to the same DR3 id; resolve by hand")
    sid = K.dr3_source_id.where(K.has_dr3, K.dr4_source_id)
    if sid.duplicated().any():
        raise SystemExit("duplicate checker source_id after mapping")
    I = pd.DataFrame(dict(source_id=sid.astype("int64"), dr4_source_id=K.dr4_source_id.astype("int64"), has_dr3=K.has_dr3,
                          ra=K.ra.astype(float), dec=K.dec.astype(float), period_d=K.period.astype(float)))
    I.to_csv(os.path.join(a.out_dir, "in_dr4hits.csv"), index=False)
    Z = I[["source_id", "ra", "dec", "period_d"]].assign(radius_arcsec=10.0)
    Z.to_csv(os.path.join(a.out_dir, "..", "zvar", "in_dr4hits.csv"), index=False)
    print(f"PASS {len(D)}; DR3 match {int(D.has_dr3.sum())}; neighbour-tested {int(D.prefix_run.sum())}, "
          f"rejected {int(D.neighbour_reject.sum())}; to check {len(I)}; TAP calls {_used}")


if __name__ == "__main__":
    main()
