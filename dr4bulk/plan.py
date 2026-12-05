"""Build south_files.txt: EpochPhotometry files whose HEALPix region cell reaches dec < -30. No data is read:
the region name is a base pixel (0-9,A,B) followed by quadtree digits, i.e. one nested HEALPix cell."""
import numpy as np, hashlib, sys
from astropy_healpix import HEALPix
import astropy.units as u

def region_cell(region):
    base = int(region[0], 12); dig = region[1:]; L = len(dig)
    p = base * 4 ** L + (int(dig, 4) if dig else 0)
    return L, p

def cell_decmin(L, p):
    hp = HEALPix(nside=2 ** max(L, 0), order="nested")
    lon, lat = hp.boundaries_lonlat(np.array([p]), step=4)
    return float(lat.deg.min())

def region_of(fn): return fn.split("region=")[1].split("/")[0]

if __name__ == "__main__":
    rows = []
    for l in open("epoch_files.txt"):
        fn, sz = l.rstrip("\n").split("\t"); fn = fn.lstrip("./")
        L, p = region_cell(region_of(fn))
        d = cell_decmin(L, p)
        if d < -30:
            h = int(hashlib.sha1(fn.encode()).hexdigest(), 16)
            rows.append((h, fn, sz, round(d, 1)))
    rows.sort()
    with open("south_files.txt", "w") as f:
        for h, fn, sz, d in rows:
            f.write(f"{'validation' if h % 10 == 0 else 'search'}\t{fn}\t{sz}\t{d}\n")
    print(len(rows), sum(1 for r in rows if r[0] % 10 == 0))
