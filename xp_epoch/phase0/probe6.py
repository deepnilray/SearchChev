"""Probe 6: which bits of transit_id carry the field of view and the CCD row, read from one golden-sample row group.
For each bit offset k, the distinct values of (transit_id >> k) & 7 and & 1, their counts, and how
bp_ac_window_centre differs between the groups."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "../pilot")
from common import read_rg, file_list
fn = file_list()[1234]
d = read_rg(fn, 0, columns=["source_id", "transit_id", "bp_obs_time", "bp_gate", "bp_ac_window_centre", "rp_ac_window_centre",
                            "window_class", "bp_ac_rate", "bp_ac_ce", "bp_ccd_info_flags", "bp_ccd_proc_flags"])
print(fn, len(d), "rows", d.source_id.nunique(), "sources")
d = d.dropna(subset=["transit_id"]); t = d.transit_id.astype("int64").to_numpy()
ac = d.bp_ac_window_centre.to_numpy(float)
for k in range(0, 40):
    v3 = (t >> k) & 7; v1 = (t >> k) & 1
    u3, c3 = np.unique(v3, return_counts=True)
    print(f"k={k:2d} &7 values {dict(zip(u3.tolist(), c3.tolist()))}  &1 frac {v1.mean():.3f}  "
          f"ac_centre mean bit0 {np.nanmean(ac[v1 == 0]) if (v1 == 0).any() else float('nan'):.1f} bit1 {np.nanmean(ac[v1 == 1]) if (v1 == 1).any() else float('nan'):.1f}")
for c in ["bp_gate", "window_class", "bp_ccd_info_flags", "bp_ccd_proc_flags"]:
    print(c, d[c].value_counts().head(12).to_dict())
for c in ["bp_ac_window_centre", "rp_ac_window_centre", "bp_ac_rate", "bp_ac_ce"]:
    print(c, d[c].describe().round(3).to_dict())
# per source: does bp_obs_time map one-to-one to transit_id ordering?
s = d[d.source_id == d.source_id.iloc[0]].sort_values("bp_obs_time")
print("first source transit_id diffs (top bits) vs obs time:")
print(pd.DataFrame({"t": s.transit_id.values[:12], "obs": s.bp_obs_time.values[:12]}).to_string())
