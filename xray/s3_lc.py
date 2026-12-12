"""Step 3: ZTF DR23 (dec > -30) and Gaia DR4 epoch-photometry light-curve analysis of selected counterparts.
usage: python s3_lc.py <selected.csv> <out.csv> [shard n_shards]"""
import io, os, sys, time
import numpy as np, pandas as pd, requests
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import common as C, ztfbatch as Z
ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def tap(q):
    def f():
        r = requests.post(ARI, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600); r.raise_for_status()
        return pd.read_csv(io.StringIO(r.text))
    return C.retry(f, n=4, wait=30)


def dr4_ids(ids):
    out = []
    for i in range(0, len(ids), 400):
        x = tap("SELECT dr3_source_id, source_id AS dr4_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN (%s)" % ",".join(map(str, ids[i:i + 400])))
        if x is None: return None
        out.append(x)
    x = pd.concat(out).sort_values("angular_distance").drop_duplicates("dr3_source_id")
    return dict(zip(x.dr3_source_id, x.dr4_id))


def dr4_epochs(ids3):
    """dict dr3 id -> (t, g, err); also returns status. Uses the bulk-download repository as in dr4_prediction/p2_github.py."""
    m = dr4_ids(ids3)
    if m is None: return {}, "neighbourhood_query_failed"
    cwd = os.getcwd(); os.chdir(os.path.join(HERE, "..", "dr4_prediction")); sys.path.insert(0, os.getcwd())
    try:
        import p2_github as P
        inv = {v: k for k, v in m.items()}
        E = P.to_long(P.fetch_bulk(list(m.values())), inv)
    except Exception as ex:
        return {}, "bulk_failed:" + str(ex)[:100]
    finally:
        os.chdir(cwd)
    res = {int(k): (g.time.values, g.mag.values, g.mag_err.values) for k, g in E.groupby("dr3_source_id")}
    return res, "ok"


def analyse(df, log=print):
    rows = {int(s): dict(source_id=int(s)) for s in df.source_id}
    south = df[df.dec <= -30]; north = df[df.dec > -30]; south_ids = {int(s) for s in south.source_id}
    lcs, errs, outside = {}, [], set()
    if len(north):
        lcs, errs, outside = Z.fetch(north[["source_id", "ra", "dec"]], workers=4, log=log)
    for s, r in rows.items():
        if s in outside or s in south_ids: r["ztf_status"] = "no_coverage"; continue
        c = Z.best_curve(lcs.get(s, []), "r"); g = Z.best_curve(lcs.get(s, []), "g")
        if c is None and g is None: r["ztf_status"] = "no_lc" if not errs else "no_lc_or_error"; continue
        r["ztf_status"] = "ok"
        for tag, x in (("r", c), ("g", g)):
            if x is None: continue
            m = C.lc_metrics(x["t"], x["m"], x["e"])
            r.update({f"z{tag}_{k}": v for k, v in m.items()}); r[f"z{tag}_flags"] = ";".join(C.lc_flags(m, "ztf"))
    log(f"ZTF done; partition errors {len(errs)}: {errs[:3]}")
    ep, st = dr4_epochs([int(s) for s in df.source_id])
    for s, r in rows.items():
        r["dr4_status"] = st if st != "ok" else ("ok" if s in ep else "no_dr4_epochs")
        if s in ep:
            t, y, e = ep[s]; m = C.lc_metrics(t, y, e, fmax=50.0, mjd_offset=C.GAIA_MJD_OFFSET)
            r.update({f"d4_{k}": v for k, v in m.items()}); r["d4_flags"] = ";".join(C.lc_flags(m, "dr4"))
    O = pd.DataFrame(list(rows.values()))
    return O, errs


if __name__ == "__main__":
    S = pd.read_csv(sys.argv[1])
    if len(sys.argv) > 4: S = S.iloc[int(sys.argv[3])::int(sys.argv[4])]
    O, errs = analyse(S)
    O = S[["source_id", "ra", "dec"]].merge(O, on="source_id"); O.to_csv(sys.argv[2], index=False)
    print(O.ztf_status.value_counts().to_dict(), O.dr4_status.value_counts().to_dict())
