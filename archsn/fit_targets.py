"""Build the input list for xpfit.py: the 42 TNS-reported transients (role=target) and control supernovae of published
type from Gaia Science Alerts (role=control_Ia / control_II), matched to the targets' brightness (alert mag 16.5-19.5).
usage: python fit_targets.py OUT.csv [XPDIR]
With XPDIR, controls are restricted to those whose epoch spectra were saved there (if any are), so the fit does not
depend on the Gaia archive being up."""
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

r = requests.get("https://gsaweb.ast.cam.ac.uk/alerts/alertsindex.csv", timeout=180); r.raise_for_status()
rd = list(csv.reader(io.StringIO(r.text), skipinitialspace=True))
hdr = [c.strip("# ").strip() for c in rd[0]]; ic = [h.lower() for h in hdr].index("comment")
rows = []
for p in rd[1:]:
    if len(p) < len(hdr): continue
    x = len(p) - len(hdr)                       # unquoted commas inside Comment (TNSid follows it)
    p = p[:ic] + [",".join(p[ic:ic + x + 1])] + p[ic + x + 1:]
    rows.append(dict(zip(hdr, [v.strip() for v in p])))
g = pd.DataFrame(rows)
col = {c.lower(): c for c in g.columns}
# same typing rule as xpfetch.py: Class is authoritative; Comment only when Class does not name an SN, and not when
# the comment negates
c1, c2 = g[col["class"]].fillna(""), g[col["comment"]].fillna("")
txt = c1.where(c1.str.contains("SN", case=False), c1 + " " + c2.where(~c2.str.contains(r"\b(?:not|no|non)\b", case=False), ""))
g["type"] = np.where(txt.str.contains(r"\bSN ?Ia\b", case=False), "Ia",
                     np.where(txt.str.contains(r"\bSN ?II", case=False), "II", None))
g["zc"] = (c1 + " " + c2).str.extract(r"z\s*[=~]\s*(0\.\d+)", expand=False).astype(float)
g["mag"] = pd.to_numeric(g[col["alertmag"]], errors="coerce")
g = g[g.type.notna() & g.mag.between(16.5, 19.5)]
al = pd.read_csv("archsn/alerts_cache.csv", dtype={"source_id": str}).dropna(subset=["source_id"])
al["name"] = al.name.astype(str).str.strip()
g = g.merge(al[["source_id", "name"]].drop_duplicates("name"), left_on=col["name"], right_on="name")
if len(sys.argv) > 2:
    have = {os.path.basename(f).split(".")[0] for f in glob.glob(os.path.join(sys.argv[2], "*.*"))}
    if g.source_id.isin(have).any(): g = g[g.source_id.isin(have)]
g["mjd"] = Time(pd.to_datetime(g[col["date"]]).dt.strftime("%Y-%m-%dT%H:%M:%S").tolist()).mjd
g = g.sort_values("mag")
C = pd.concat([g[g.type == "Ia"].head(25), g[g.type == "II"].head(25)])
C = pd.DataFrame(dict(source_id=C.source_id, tns_name=C[col["name"]], role="control_" + C.type,
                      mjd_nondet=C.mjd - 60, mjd_peak=C.mjd, z=C.zc, z_spec=C.zc.notna(), mag=C.mag))
C = C[~C.source_id.isin(T.source_id)].drop_duplicates("source_id")      # a target is never treated as a control
out = pd.concat([C, T], ignore_index=True)    # controls first: the gates are scored before any target is looked at
out.to_csv(sys.argv[1], index=False)
print(out.role.value_counts().to_dict(), "targets with z:", int(T.z.notna().sum()), "spec:", int(T.z_spec.sum()))
