"""Vetted catalogue stars (freeze/catalogue_v2_core.csv) that Gaia DR4 does not flag VARIABLE (best DR4 match per source)."""
import os, pandas as pd
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
f = pd.read_csv("dr4_prediction/dr4_flags_raw.csv").sort_values(["probable_match", "angular_distance"], ascending=[False, True]).drop_duplicates("sid")
c = pd.read_csv("release_v11/zenodo/catalogue_v2.csv")
core = pd.read_csv("freeze/catalogue_v2_core.csv")
assert set(core.source_id) == set(c.source_id)
m = c.merge(f[["sid", "phot_variable_flag"]], left_on="source_id", right_on="sid", how="left")
m = m[m.phot_variable_flag != "VARIABLE"].copy()
m["dr4_flag"] = m.phot_variable_flag.fillna("NO_FLAG")
m["status"] = "not_claimed"
m.loc[m.known_in_catalogue, "status"] = "known"
m.loc[m.new_variable, "status"] = "new"
o = m[["source_id", "ra", "dec", "period_d", "amp_r_mag", "G", "grade", "dr4_flag", "status", "scope_status"]].sort_values(["status", "source_id"])
o.to_csv("dr4_followup/still_missed_catalogue.csv", index=False)
print(len(c), "vetted;", len(o), "not VARIABLE")
print(pd.crosstab(o.dr4_flag, o.status, margins=True))
print(o[["period_d", "amp_r_mag", "G"]].median().to_dict(), "catalogue medians", c[["period_d", "amp_r_mag", "G"]].median().to_dict())
n = pd.read_csv("release_v11/zenodo/new_variables_v2.csv").merge(f[["sid", "phot_variable_flag"]], left_on="source_id", right_on="sid", how="left")
print("new variables:", len(n), n.phot_variable_flag.value_counts(dropna=False).to_dict())

import io, time, requests
def q(s):
    for k in range(6):
        r = requests.post("https://gaia.ari.uni-heidelberg.de/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s), timeout=300)
        if r.ok: return pd.read_csv(io.StringIO(r.text))
        time.sleep(15 * (k + 1))
    r.raise_for_status()
d = pd.read_csv("dr4_prediction/dr4_flags_raw.csv").sort_values(["probable_match", "angular_distance"], ascending=[False, True]).drop_duplicates("sid").set_index("sid").dr4_id
near = []
for r in o.itertuples():
    c = q(f"select source_id,phot_variable_flag,distance(point('ICRS',ra,dec),point('ICRS',{r.ra},{r.dec}))*3600 as sep from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{r.ra},{r.dec},{3/3600}))")
    own = d.get(r.source_id)
    near.append(bool(((c.source_id != own) & (c.phot_variable_flag == "VARIABLE") & (c.sep < 2)).any()))
o["dr4_variable_neighbour_2as"] = near
o.to_csv("dr4_followup/still_missed_catalogue.csv", index=False)
print("with a DR4 VARIABLE neighbour within 2 arcsec:", sum(near), "of", len(o), "| by status", o[o.dr4_variable_neighbour_2as].status.value_counts().to_dict())
