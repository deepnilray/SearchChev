"""Build the input list for xpfit.py: the 42 TNS-reported transients (role=target) and control supernovae of published
type from Gaia Science Alerts (role=control_Ia / control_II), matched to the targets' brightness (alert mag 16.5-19.5).
usage: python fit_targets.py OUT.csv [XPDIR]
With XPDIR, controls whose epoch spectra were saved there are preferred in each magnitude bin (the rest are fetched
from the Gaia archive by xpfit.py)."""
import sys, os, io, csv, glob, requests, numpy as np, pandas as pd
from astropy.time import Time

T = pd.read_csv("archsn/specz_targets.csv", dtype={"source_id": str})
# host_z.csv mixes exact integer ids (spectroscopic z) with float-formatted ids (photometric z, written through a
# float column, so the last digits are lost): match exact ids first, then the rest on float value.
z = pd.read_csv("archsn/host_z.csv", dtype={"source_id": str})
exact = z.source_id.str.fullmatch(r"\d+")
zs = z[exact].drop_duplicates("source_id").set_index("source_id").z
zp = z[~exact].assign(f=lambda d: d.source_id.astype(float)).drop_duplicates("f").set_index("f").z
T["z"] = T.source_id.map(zs); T["z_spec"] = T.z.notna()
fz = T.source_id.astype(float).map(zp)
T.loc[T.z.isna(), "z"] = fz[T.z.isna()]
assert T.source_id.astype(float).duplicated().sum() == 0, "float-id matching is ambiguous"
T = T.assign(role="target", mag=np.nan)[["source_id", "tns_name", "role", "mjd_nondet", "mjd_peak", "z", "z_spec", "mag"]]

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from alerts_index import typed_alerts, pick_controls         # gsaweb, else TNS; same typing rule and 16.5-19.5 window as xpfetch.py
g = typed_alerts()
al = pd.read_csv("archsn/alerts_cache.csv", dtype={"source_id": str}).dropna(subset=["source_id"])
al["name"] = al.name.astype(str).str.strip()
g = g.merge(al[["source_id", "name"]].drop_duplicates("name"), on="name")
have = {os.path.basename(f).split(".")[0] for f in glob.glob(os.path.join(sys.argv[2], "*.*"))} if len(sys.argv) > 2 else set()
g = g[g.mjd.notna() & ~g.source_id.isin(T.source_id)]
C = pick_controls(g, have)          # 9 per type per magnitude bin, saved spectra first (archive fetch for the rest)
C = pd.DataFrame(dict(source_id=C.source_id, tns_name=C["name"], role="control_" + C.type,
                      mjd_nondet=C.mjd - 60, mjd_peak=C.mjd, z=C.zc, z_spec=C.zc.notna(), mag=C.mag))
C = C[~C.source_id.isin(T.source_id)].drop_duplicates("source_id")      # a target is never treated as a control
out = pd.concat([C, T], ignore_index=True)    # controls first: the gates are scored before any target is looked at
out.to_csv(sys.argv[1], index=False)
print(out.role.value_counts().to_dict(), "targets with z:", int(T.z.notna().sum()), "spec:", int(T.z_spec.sum()))
