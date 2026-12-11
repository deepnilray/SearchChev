"""Cross-match an allstats table (validation phase) with VSX periodic variables within 1.5 arcsec.
Used by runner.py on the runner, before the per-file outputs are sealed, so only rows of known VSX stars stay readable."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

RADIUS_AS = 1.5

def xyz(ra, de):
    ra, de = np.radians(np.asarray(ra, float)), np.radians(np.asarray(de, float))
    return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]

def match(A, V, radius_as=RADIUS_AS):
    """Rows of A with a VSX entry within radius_as (nearest one), with vsx_name, vsx_type, vsx_period, vsx_amp added."""
    A = A[np.isfinite(A.ra.astype(float)) & np.isfinite(A.dec.astype(float))]
    if len(A) == 0 or len(V) == 0:
        return A.iloc[:0].assign(vsx_name=[], vsx_type=[], vsx_period=[], vsx_amp=[])
    dist, j = cKDTree(xyz(V.RAJ2000.values, V.DEJ2000.values)).query(xyz(A.ra.values, A.dec.values),
                                                                    distance_upper_bound=2 * np.sin(np.radians(radius_as / 3600) / 2))
    hit = np.isfinite(dist); M = A[hit].copy(); v = V.iloc[j[hit]].reset_index(drop=True)
    M["vsx_name"] = v.Name.values; M["vsx_type"] = v.Type.values; M["vsx_period"] = v.Period.values; M["vsx_amp"] = (v["min"] - v["max"]).values
    return M
