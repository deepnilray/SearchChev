"""Step 1-2: eRASS1 (eROSITA-DE DR1) point sources with Gaia DR3 NWAY counterparts (Salvato et al. 2025), frozen selection.
usage: python s1_select.py <out_dir> [catalogue.colfits]"""
import os, sys, tarfile, json, requests
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C

out = sys.argv[1]; os.makedirs(out, exist_ok=True)
path = sys.argv[2] if len(sys.argv) > 2 else None
if not path:
    tgz = os.path.join(out, "gdr3.tgz")
    with requests.get(C.CAT_URL, stream=True, timeout=600) as r:
        r.raise_for_status()
        with open(tgz, "wb") as f:
            for ch in r.iter_content(1 << 22): f.write(ch)
    with tarfile.open(tgz) as t: t.extractall(os.path.join(out, "cat"))
    path = os.path.join(out, "cat", "Salvato_etal2025_DR1_GDR3.colfits")
df = C.read_catalog(path)
S = {"rows_in_catalogue": len(df), "clean_point_like": int(df.clean.sum())}
d = C.select(df)
b = C.base_mask(d)
S.update(base_clean_bestctp_det8_pany_noagn=int(b.sum()), crit_W=int(d.crit_W.sum()), crit_X=int(d.crit_X.sum()), crit_B=int(d.crit_B.sum()),
         selected=int(d.selected.sum()), selected_south_of_dec_m30=int((d.selected & (d.DEC < -30)).sum()))
sel = d[d.selected].drop_duplicates("GDR3_source_id_1").copy()
sel = sel.rename(columns={"GDR3_source_id_1": "source_id"})
sel["ra"] = sel.GDR3_ra_2020; sel["dec"] = sel.GDR3_dec_2020   # epoch-2020 Gaia position matches ZTF/DR4 epochs
sel.loc[sel.ra.isna(), "ra"] = sel.GDR3_RA_1; sel.loc[sel.dec.isna(), "dec"] = sel.GDR3_DEC_1
S["selected_unique_gaia"] = len(sel)
sel.to_csv(os.path.join(out, "selected.csv"), index=False)
# full table of base sample (for known-object recovery)
d[b].rename(columns={"GDR3_source_id_1": "source_id"})[["source_id", "GDR3_RA_1", "GDR3_DEC_1", "GDR3_ra_2020", "GDR3_dec_2020", "crit_W", "crit_X", "crit_B", "selected", "DET_LIKE_0"]].to_csv(os.path.join(out, "base.csv"), index=False)
d[d.clean & d.bestCTP & (d.GDR3_source_id_1 > 0)].rename(columns={"GDR3_source_id_1": "source_id"})[["source_id", "GDR3_RA_1", "GDR3_DEC_1", "LII", "DET_LIKE_0", "NWAY_p_any", "NWAY_p_i", "AGN", "exgal", "crit_W", "crit_X", "crit_B", "selected"]].to_csv(os.path.join(out, "allclean.csv"), index=False)
json.dump(S, open(os.path.join(out, "s1_stats.json"), "w"), indent=1); print(json.dumps(S, indent=1))
