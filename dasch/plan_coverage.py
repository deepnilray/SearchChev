"""Plan the full-sky order: count usable DASCH exposures at the centre of each nside=4 HEALPix cell
(queryexps API, sequential, polite). Usable = APASS-calibrated, limiting mag >= 14, within 4.5 deg of the plate centre.
Writes coverage_nside4.csv (cell, ra, dec, n_exposures, n_narrow); the run order is cells sorted by coverage, descending."""
import sys, time, csv, os
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, os.path.dirname(__file__))
from dasch_api import Client
from dasch_series import SERIES, SeriesKind

def main(out="coverage_nside4.csv", nside=4):
    hp = HEALPix(nside=nside, order="nested")
    c = Client()
    done = {}
    if os.path.exists(out):
        for r in csv.DictReader(open(out)): done[int(r["cell"])] = r
    f = open(out, "a", newline=""); w = csv.writer(f)
    if not done: w.writerow(["cell", "ra", "dec", "n_usable", "n_narrow", "n_patrol"]); f.flush()
    for cell in range(hp.npix):
        if cell in done: continue
        lon, lat = hp.healpix_to_lonlat(cell)
        ra, dec = lon.deg, lat.deg
        rows = c.queryexps(ra, dec)
        n = nn = npat = 0
        for r in rows:
            try:
                lm = float(r["limMagApass"]); cd = float(r["centerdist"])
            except ValueError:
                continue
            if lm < 14.0 or cd > 4.5 or r["nSolutionsApass"] in ("0", ""):
                continue
            s = SERIES.get(r["series"])
            if s is None or s.kind == SeriesKind.METEOR: continue
            n += 1; nn += s.kind == SeriesKind.NARROW; npat += s.kind == SeriesKind.PATROL
        w.writerow([cell, round(ra, 3), round(dec, 3), n, nn, npat]); f.flush()
        print(cell, ra, dec, n, nn, npat, flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:2])
