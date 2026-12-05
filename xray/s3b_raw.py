"""Merge selection + light-curve metrics -> candidates_raw.csv (BEFORE prior-art check).
usage: python s3b_raw.py <selected.csv> <lc_shard*.csv ...> <out_dir>"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def build(S, L):
    d = S.merge(L.drop(columns=["ra", "dec"], errors="ignore"), on="source_id", how="left")
    flagcols = [c for c in ("zr_flags", "zg_flags", "d4_flags") if c in d]
    for c in flagcols: d[c] = d[c].fillna("")
    d["lc_flags"] = d[flagcols].apply(lambda r: ";".join(sorted({f for v in r for f in v.split(";") if f and f != "too_few_points"})), axis=1)
    def best(r):
        for p, fl, fap in (("zr_period_d", "zr_flags", "zr_ls_fap"), ("zg_period_d", "zg_flags", "zg_ls_fap"), ("d4_period_d", "d4_flags", "d4_ls_fap")):
            if p in r and isinstance(r[fl], str) and "periodic" in r[fl]: return pd.Series([r[p], p.split("_")[0], r[fap]])
        return pd.Series([np.nan, "", np.nan])
    d[["period_d", "period_src", "period_fap"]] = d.apply(best, axis=1)
    d["n_crit"] = d.crit_W.astype(int) + d.crit_X.astype(int) + d.crit_B.astype(int)
    d["score"] = (d.lc_flags.str.count(";") + (d.lc_flags != "").astype(int)) * 2 + d.n_crit + (d.period_d.notna()).astype(int) * 2
    keep = (d.lc_flags != "") | (d.crit_W & d.crit_X)
    return d[keep].sort_values("score", ascending=False)

if __name__ == "__main__":
    S = pd.read_csv(sys.argv[1]); L = pd.concat([pd.read_csv(f) for f in sys.argv[2:-1]], ignore_index=True); out = sys.argv[-1]
    R = build(S, L); R.to_csv(os.path.join(out, "candidates_raw.csv"), index=False)
    print("selected", len(S), "with lc", int((L.ztf_status.eq("ok") | L.dr4_status.eq("ok")).sum()), "raw candidates", len(R),
          "with period", int(R.period_d.notna().sum()))
    z = R[["source_id", "ra", "dec"]].copy(); z["period_d"] = R.period_d.fillna(1.0)
    z.to_csv(os.path.join(out, "zvar_in_xray.csv"), index=False)
