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
