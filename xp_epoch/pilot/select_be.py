"""Pilot stage 1 (one runner): known Be stars -> DR4 ids -> golden-sample file and row group.
Output: work/be_targets.csv (known Be stars only; no new candidates), work/select_report.json (counts)."""
import json, os, sys
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from common import simbad, tap, file_list, region_range, footer, _fs

N_BE = int(os.environ.get("N_BE", "5000"))
os.makedirs("work", exist_ok=True)
rep = {}

# 1. SIMBAD objects of type Be* with a Gaia DR3 identifier
be = simbad("SELECT i.id AS gaia FROM basic AS b JOIN ident AS i ON i.oidref = b.oid "
            "WHERE b.otype = 'Be*' AND i.id LIKE 'Gaia DR3 %'")
s = be["gaia"].astype(str).str.replace("Gaia DR3", "", regex=False).str.strip()
be = be[s.str.fullmatch(r"\d+")].copy(); be["dr3"] = s[be.index].astype("int64")
be = be.drop_duplicates("dr3")
rep["simbad_be_with_dr3"] = len(be); print("SIMBAD Be* with DR3 id:", len(be), flush=True)

# 2. DR3 -> DR4 through gaiadr4.dr3_neighbourhood, with DR4 photometry, variability flag and blending counts
COLS = ("n.dr3_source_id, n.source_id, n.angular_distance, n.magnitude_difference, n.probable_match, "
        "g.phot_g_mean_mag, g.bp_rp, g.phot_variable_flag, g.ruwe, "
        "a.phot_bp_n_obs, a.phot_bp_n_blended_transits, a.phot_g_mean_flux, a.phot_g_flux_standard_deviation")
def chunk(ids):
    q = (f"SELECT {COLS} FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id "
         f"JOIN gaiadr4.all_source_photometry AS a ON a.source_id = n.source_id "
         f"WHERE n.dr3_source_id IN ({','.join(map(str, ids))})")
    return tap(q)
ids = be["dr3"].tolist()
parts = [chunk(ids[i:i + 800]) for i in range(0, len(ids), 800)]
m = pd.concat(parts, ignore_index=True)
# every DR4 source near a SIMBAD Be star (any match quality), kept out of the constant-star pool
m[["source_id"]].drop_duplicates().to_csv("work/be_all_ids.csv", index=False)
m["pm"] = m["probable_match"].astype(str).str.lower().isin(["true", "1", "t"])
m = m.sort_values(["dr3_source_id", "pm", "angular_distance"], ascending=[True, False, True]).drop_duplicates("dr3_source_id")
rep["mapped_to_dr4"] = len(m); rep["mapped_probable_match"] = int(m["pm"].sum())
m = m[m["pm"] & (m["phot_g_mean_mag"] < 15) & m["bp_rp"].notna()]
m = m.drop_duplicates("source_id")
rep["be_g_lt_15_probable_match"] = len(m); print("Be, probable match, G<15:", len(m), flush=True)

# 3. golden-sample file and row group of each Be star
files = file_list()
rr = [region_range(f) for f in files]
lo = np.array([a for a, b in rr], dtype=np.int64); hi = np.array([b for a, b in rr], dtype=np.int64)
cand = {}
for sid in m["source_id"].astype("int64"):
    for j in np.nonzero((lo <= sid) & (sid < hi))[0]:
        cand.setdefault(files[j], []).append(int(sid))
print("candidate files:", len(cand), flush=True)
fs = _fs()
def foot(fn):
    try: return fn, footer(fn, fs)
    except Exception as e: print("footer failed", fn, e, flush=True); return fn, None
loc = {}
with ThreadPoolExecutor(16) as ex:
    for fn, ft in ex.map(foot, list(cand)):
        if ft is None: continue
        for sid in cand[fn]:
            for rg, a, b, n in ft:
                # a source on a row-group boundary may be split across two groups: leave it out
                if a < sid < b: loc[sid] = (fn, rg, a, b)
m["file"] = m["source_id"].map(lambda s: loc.get(int(s), (None,))[0])
m["rg"] = m["source_id"].map(lambda s: loc.get(int(s), (None, -1))[1])
m["rg_min"] = m["source_id"].map(lambda s: loc.get(int(s), (None, -1, -1))[2])
m["rg_max"] = m["source_id"].map(lambda s: loc.get(int(s), (None, -1, -1, -1))[3])
rep["be_in_golden_sample_range"] = int(m["file"].notna().sum())
m = m[m["file"].notna()]
if len(m) > N_BE:
    m = m.sample(N_BE, random_state=20261212)
m = m.sort_values(["file", "rg"])
rep["be_selected"] = len(m); rep["row_groups"] = int(m.groupby(["file", "rg"]).ngroups)
m.to_csv("work/be_targets.csv", index=False)
json.dump(rep, open("work/select_report.json", "w"), indent=1); print(json.dumps(rep), flush=True)
if len(m) < 500: sys.exit("too few Be stars located: " + json.dumps(rep))
