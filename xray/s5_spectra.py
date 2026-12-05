"""Step 5: public-spectrum confirmation (DESI DR1, SDSS DR19, LAMOST). usage: python s5_spectra.py <candidates_checked.csv> <out.csv>"""
import os, sys
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spec
R = pd.read_csv(sys.argv[1])
def one(r):
    o = dict(source_id=int(r.source_id)); o.update(spec.desi(r.ra, r.dec)); o.update(spec.sdss(r.ra, r.dec)); o.update(spec.lamost(r.ra, r.dec)); return o
with ThreadPoolExecutor(4) as ex: rows = list(ex.map(one, R.itertuples()))
P = pd.DataFrame(rows); X = R.merge(P, on="source_id"); X.to_csv(sys.argv[2], index=False)
print({c: X[c].value_counts().to_dict() for c in ("desi_status", "sdss_status") if c in X}); print("emission", X.get("desi_emission", pd.Series(dtype=str)).value_counts().to_dict())
