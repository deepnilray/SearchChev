"""Do the pipeline's ZTF periods match the catalogued periods of the recovered known CVs? usage: python validate_periods.py <dir with known_recovery.csv> <out_dir>"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, ztfbatch as Z
D = sys.argv[1]; out = sys.argv[2]
K = pd.read_csv(os.path.join(D, "known_recovery.csv")); S = pd.read_csv(os.path.join(D, "selected.csv"))
K = K[K.selected & (K.period_d > 0.02) & (K.period_d < 20)].drop_duplicates("source_id").drop(columns=["ra", "dec"]).merge(S[["source_id", "ra", "dec"]], on="source_id")
K = K[K.dec > -30]
lcs, errs, _ = Z.fetch(K[["source_id", "ra", "dec"]], workers=4)
rows = []
for r in K.itertuples():
    row = dict(source_id=r.source_id, name=r.name, src=r.src, otype=r.otype, known_period_d=r.period_d)
    for band in ("r", "g"):
        c = Z.best_curve(lcs.get(r.source_id, []), band)
        if c is None: continue
        m = C.lc_metrics(c["t"], c["m"], c["e"]); fl = C.lc_flags(m)
        row.update({f"{band}_n": m["n"], f"{band}_period_d": m.get("period_d"), f"{band}_fap": m.get("ls_fap"), f"{band}_flags": ";".join(fl),
                    f"{band}_match": C.period_match(m.get("period_d"), r.period_d)})
    rows.append(row)
R = pd.DataFrame(rows); R.to_csv(os.path.join(out, "known_period_recovery.csv"), index=False)
has = R[R.get("r_n", pd.Series(dtype=float)).notna() | R.get("g_n", pd.Series(dtype=float)).notna()]
anym = has[["r_match", "g_match"]].fillna(False).any(axis=1) if len(has) else pd.Series(dtype=bool)
per = has[has[["r_flags", "g_flags"]].fillna("").apply(lambda x: "periodic" in ";".join(x), axis=1)] if len(has) else has
perm = per[per[["r_match", "g_match"]].fillna(False).any(axis=1)] if len(per) else per
st = dict(known_selected_with_catalogued_period_dec_gt_m30=len(K), with_ztf_lc=len(has), period_matches_x0p5_1_2_within_1pct=int(anym.sum()),
          flagged_periodic=len(per), flagged_periodic_and_match=len(perm),
          fraction_match_of_flagged=round(len(perm) / len(per), 3) if len(per) else None, fraction_match_of_all_with_lc=round(float(anym.mean()), 3) if len(has) else None)
json.dump(st, open(os.path.join(out, "known_period_stats.json"), "w"), indent=1); print(json.dumps(st, indent=1))
