"""Known-object recovery: catalogued CVs (Ritter-Kolb, VSX UG/NL/AM/DQ/CV) inside the eRASS1 footprint versus the frozen selection.
usage: python validate_known.py <dir with known_raw.csv, allclean.csv, base.csv, selected.csv>   -> known_recovery.csv, known_stats.json"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import xmatch
from astropy.coordinates import SkyCoord
import astropy.units as u

D = sys.argv[1]
K = pd.read_csv(os.path.join(D, "known_raw.csv"))
K = K[K.otype.fillna("").str.match(r"^(UG|NL|AM|DQ|CV|DN|NA|AS|IP|SW|VY|WZ|SU|ZC|UX|XB)") & ~K.otype.fillna("").str.startswith("ZAND")]
K = K[K.ra.notna() & K.dec.notna()].copy()
g = SkyCoord(K.ra.values * u.deg, K.dec.values * u.deg).galactic
K["l"] = g.l.deg; K = K[K.l >= 180].copy()
A = pd.read_csv(os.path.join(D, "allclean.csv"))
S = pd.read_csv(os.path.join(D, "selected.csv"))
B = pd.read_csv(os.path.join(D, "base.csv"))
idx, sep = xmatch(K.ra.values, K.dec.values, A.GDR3_RA_1.values, A.GDR3_DEC_1.values, 3.0)
K["has_clean_xray_cp"] = np.isfinite(sep); K["sep"] = sep
K["source_id"] = np.where(np.isfinite(sep), A.source_id.values[np.minimum(idx, len(A) - 1)], 0)
K["in_base"] = K.source_id.isin(B.source_id); K["selected"] = K.source_id.isin(S.source_id)
for c in ("crit_W", "crit_X", "crit_B"): K[c] = K.source_id.isin(S.source_id[S[c]])
K = K.drop_duplicates(["source_id", "name"]); K.to_csv(os.path.join(D, "known_recovery.csv"), index=False)
a = K[K.has_clean_xray_cp & (K.source_id > 0)].drop_duplicates("source_id")
st = dict(known_in_west_hemisphere=len(K), with_clean_erass1_gaia_counterpart_3arcsec=len(a), pass_base_cuts=int(a.in_base.sum()),
          recovered_by_selection=int(a.selected.sum()), recall_given_clean_counterpart=round(float(a.selected.mean()), 3),
          recall_given_base_cuts=round(float(a[a.in_base].selected.mean()), 3) if a.in_base.sum() else None,
          by_criterion={c: int(a[c].sum()) for c in ("crit_W", "crit_X", "crit_B")})
json.dump(st, open(os.path.join(D, "known_stats.json"), "w"), indent=1); print(json.dumps(st, indent=1))
