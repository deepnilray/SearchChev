"""Fresh test fields for the frozen gradual-change rule (century/FROZEN.md), built on GitHub Actions from Gaia DR3.
Targets: Gaia DR3 stars with G 9.5-10.5 taken in order of random_index (a fixed pseudo-random order of the catalogue),
keeping a star only if it lies more than SEP_P1 deg from every Phase 1 target and more than SEP_OWN deg from every
target already kept, until N_FIELDS targets. The fields around them (model/fetch as in Phase 1) supply the comparison
stars, twins and injection hosts of G 9-11 on which the frozen rule is tested.
Usage: python testfields.py PHASE1_TARGETS.csv OUT.csv"""
import sys
import numpy as np
import pandas as pd
from common import tap

N_FIELDS = 600
NSHARD = 2
SEP_P1, SEP_OWN = 3.0, 3.0     # Phase 1 stars that still fall in a test field are dropped by source id (model.build exclude)
RI_MAX = 20_000_000
QUERY = ("SELECT TOP 20000 source_id, ra, dec, phot_g_mean_mag, bp_rp, random_index FROM gaiadr3.gaia_source "
         f"WHERE random_index < {RI_MAX} AND phot_g_mean_mag BETWEEN 9.5 AND 10.5 ORDER BY random_index")


def sep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def pick(cand, p1, n=N_FIELDS):
    kra, kde, keep = [], [], []
    for i, r in enumerate(cand.itertuples()):
        if len(p1) and sep(r.ra, r.dec, p1.ra.values, p1.dec.values).min() <= SEP_P1: continue
        if kra and sep(r.ra, r.dec, np.array(kra), np.array(kde)).min() <= SEP_OWN: continue
        kra.append(r.ra); kde.append(r.dec); keep.append(i)
        if len(keep) == n: break
    return cand.iloc[keep]


def main():
    p1 = pd.read_csv(sys.argv[1]).dropna(subset=["ra", "dec"])
    g = tap(QUERY, timeout=900).sort_values("random_index")
    print(len(g), "Gaia candidates", flush=True)
    t = pick(g, p1).reset_index(drop=True)
    print(len(t), "test targets", flush=True)
    t = pd.DataFrame(dict(name=["DR3_" + str(int(s)) for s in t.source_id], sample="testfield", ra=t.ra, dec=t.dec,
                          mag=t.phot_g_mean_mag))
    t = t.sort_values("ra").reset_index(drop=True)
    t["shard"] = (np.arange(len(t)) * NSHARD) // max(len(t), 1)     # contiguous RA ranges of equal size
    t[["name", "sample", "shard", "ra", "dec", "mag"]].to_csv(sys.argv[2], index=False)


if __name__ == "__main__":
    main()
