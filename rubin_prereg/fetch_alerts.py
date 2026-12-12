"""fetch_alerts.py - scoring-time adapter (run only after the window closes and the Zenodo record exists).

For every listed star (variables and controls) it asks the ALeRCE LSST service for objects within SEARCH_AS of
the star and for up to N_NEIGH other objects within VISIT_RADIUS_DEG, and writes the CACHE tables score.py reads:
  star_sources.csv     star_id, object_id, ra, dec, mjd_tai, band, flux, flux_err  (DiaSources of objects near the star)
  neighbour_epochs.csv star_id, object_id, mjd_tai                                  (DiaSource + forced epochs of others)
  fetch_log.json       per-star status; stars whose queries failed are listed (score.py reports them as not fetched)
This file is an adapter, not part of the frozen rules: a change to it is logged in DEVIATIONS.md, while core.py
and score.py stay byte-identical to the hashed copies. Usage: python fetch_alerts.py PKG CACHE [--shard i --nshards n]; then python fetch_alerts.py PKG CACHE --merge
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core as C

SEARCH_AS, N_NEIGH, PAGE = 3.0, 15, 1000
MJD = ["midpointMjdTai", "midpoint_mjd_tai", "mjd", "MJD"]
FLUX = ["psfFlux", "psf_flux", "psfDiffFlux", "psf_diff_flux"]              # difference flux only
FERR = ["psfFluxErr", "psf_flux_err", "psfDiffFluxErr", "psf_diff_flux_err"]
BAND = ["band", "filterName", "fid", "filter"]
OID = ["oid", "objectId", "diaObjectId", "object_id"]
RA, DEC = ["ra", "meanra", "RA"], ["dec", "meandec", "DEC"]


def col(d, names):
    for n in names:
        if n in d.columns:
            return n
    raise KeyError(f"none of {names} in {list(d.columns)[:40]}")


def retry(f, *a, **k):
    for i in range(4):
        try:
            return f(*a, **k)
        except Exception:
            if i == 3:
                raise
            time.sleep(5 * (i + 1))


def cone(al, ra, dec, rad_as):
    d = retry(al.query_objects, survey="lsst", ra=ra, dec=dec, radius=rad_as, page_size=PAGE, format="pandas")
    return d if d is not None else pd.DataFrame()


def epochs(al, oid, kind):
    f = al.query_detections if kind == "det" else al.query_forced_photometry
    d = retry(f, oid, survey="lsst", format="pandas")
    return d if d is not None and len(d) else pd.DataFrame()


def merge(cache):
    """Join shard outputs into the three files score.py reads."""
    import glob
    for k in ("star_sources", "neighbour_epochs"):
        fs = sorted(glob.glob(os.path.join(cache, f"{k}_shard*.csv")))
        pd.concat([pd.read_csv(f) for f in fs]).to_csv(os.path.join(cache, f"{k}.csv"), index=False)
    log = dict(ok=[], failed={})
    for f in sorted(glob.glob(os.path.join(cache, "fetch_log_shard*.json"))):
        d = json.load(open(f))
        log["ok"] += d["ok"]
        log["failed"].update(d["failed"])
    json.dump(log, open(os.path.join(cache, "fetch_log.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pkg"); ap.add_argument("cache")
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.merge:
        return merge(a.cache)
    from alerce.core import Alerce
    al = Alerce()
    os.makedirs(a.cache, exist_ok=True)
    st = pd.read_csv(os.path.join(a.pkg, "predictions_stars.csv"))[["star_id", "ra", "dec"]]
    ct = pd.read_csv(os.path.join(a.pkg, "controls.csv"))[["star_id", "ra", "dec"]]
    allst = pd.concat([st, ct]).drop_duplicates("star_id").sort_values("star_id").iloc[a.shard::a.nshards]
    src, nb, log = [], [], dict(ok=[], failed={})
    for r in allst.itertuples():
        try:
            near = cone(al, r.ra, r.dec, SEARCH_AS)
            own = set()
            if len(near):
                oc = col(near, OID)
                for oid in near[oc]:
                    d = epochs(al, oid, "det")
                    if not len(d):
                        continue
                    own.add(oid)
                    src.append(pd.DataFrame(dict(star_id=r.star_id, object_id=oid, ra=d[col(d, RA)], dec=d[col(d, DEC)],
                                                 mjd_tai=d[col(d, MJD)], band=d[col(d, BAND)],
                                                 flux=d[col(d, FLUX)], flux_err=d[col(d, FERR)])))
            wide = cone(al, r.ra, r.dec, C.VISIT_RADIUS_DEG * 3600)
            if len(wide):
                oc = col(wide, OID)
                w = wide[~wide[oc].isin(own)].copy()
                w["sep"] = C.sep_arcsec(r.ra, r.dec, w[col(w, RA)].values, w[col(w, DEC)].values)
                for oid in w.sort_values("sep")[oc].head(N_NEIGH):
                    for kind in ("det", "forced"):
                        d = epochs(al, oid, kind)
                        if len(d):
                            nb.append(pd.DataFrame(dict(star_id=r.star_id, object_id=oid, mjd_tai=d[col(d, MJD)])))
            log["ok"].append(r.star_id)
        except Exception as ex:
            log["failed"][str(r.star_id)] = repr(ex)[:300]
    cols_s = ["star_id", "object_id", "ra", "dec", "mjd_tai", "band", "flux", "flux_err"]
    (pd.concat(src) if src else pd.DataFrame(columns=cols_s)).to_csv(
        os.path.join(a.cache, f"star_sources_shard{a.shard}.csv"), index=False)
    (pd.concat(nb) if nb else pd.DataFrame(columns=["star_id", "object_id", "mjd_tai"])).to_csv(
        os.path.join(a.cache, f"neighbour_epochs_shard{a.shard}.csv"), index=False)
    json.dump(log, open(os.path.join(a.cache, f"fetch_log_shard{a.shard}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
