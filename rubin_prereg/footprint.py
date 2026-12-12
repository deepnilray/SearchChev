"""footprint.py - where Rubin's public alert stream has been active so far, from aggregate broker data.

Pages through ALeRCE's LSST object table (most recently detected first, when ordering is supported) and keeps
only HEALPix nside-8 aggregates: objects and distinct nights per pixel over the last LOOKBACK_D days. No
position-based query is made, nothing is matched to any listed star, and no per-object row is saved. It also
records the API's column names and one unrelated object's detection / forced-photometry columns (needed to
write the scoring adapter). Usage: python footprint.py OUT.json
"""
import json, sys, time, traceback
import numpy as np, pandas as pd

LOOKBACK_D, MAX_PAGES, PAGE = 30.0, 300, 1000


def col(d, names):
    for n in names:
        if n in d.columns:
            return n
    return None


def main(out):
    from astropy.time import Time
    from astropy_healpix import HEALPix
    import astropy.units as u
    from alerce.core import Alerce
    a = Alerce()
    now = Time.now().mjd
    rep = dict(status="fail", created_utc=Time.now().isot, lookback_d=LOOKBACK_D, tries=[])
    frames, kw_ok = [], None
    trials = [dict(order_by="lastmjd", order_mode="DESC"), dict(lastmjd=[now - LOOKBACK_D, now + 1]),
              dict(firstmjd=[now - LOOKBACK_D, now + 1]), dict()]
    for kw in trials:
        try:
            d = a.query_objects(survey="lsst", page=1, page_size=PAGE, format="pandas", **kw)
            rep["tries"].append(dict(kw={k: str(v) for k, v in kw.items()}, rows=int(len(d)), columns=list(d.columns)[:60]))
            if len(d):
                kw_ok, frames = kw, [d]
                break
        except Exception as ex:
            rep["tries"].append(dict(kw={k: str(v) for k, v in kw.items()}, error=repr(ex)[:300]))
    if kw_ok is None:
        json.dump(rep, open(out, "w"), indent=1); return
    for p in range(2, MAX_PAGES + 1):
        try:
            d = a.query_objects(survey="lsst", page=p, page_size=PAGE, format="pandas", **kw_ok)
        except Exception as ex:
            rep["stopped"] = f"page {p}: {repr(ex)[:200]}"; break
        if len(d) == 0:
            break
        frames.append(d)
        tc = col(d, ["lastmjd", "lastMjd", "last_mjd"])
        if kw_ok.get("order_by") and tc and d[tc].max() < now - LOOKBACK_D:
            break
        time.sleep(0.2)
    d = pd.concat(frames, ignore_index=True)
    rc, dc = col(d, ["meanra", "ra", "raMean", "ra_mean"]), col(d, ["meandec", "dec", "decMean", "dec_mean"])
    lc, fc = col(d, ["lastmjd", "lastMjd", "last_mjd"]), col(d, ["firstmjd", "firstMjd", "first_mjd"])
    rep.update(kwargs_used={k: str(v) for k, v in kw_ok.items()}, rows=int(len(d)), columns=list(d.columns),
               ra_col=rc, dec_col=dc, last_col=lc, first_col=fc)
    if rc is None or dc is None or lc is None:
        json.dump(rep, open(out, "w"), indent=1); return
    # paging stops at MAX_PAGES x PAGE objects: if the oldest kept object is newer than the lookback start,
    # the night counts cover less than LOOKBACK_D and build.py ignores this footprint
    rep["truncated"] = bool(len(d) >= MAX_PAGES * PAGE and d[lc].min() > now - LOOKBACK_D + 1)
    d = d[d[lc] >= now - LOOKBACK_D]
    hp = HEALPix(nside=8, order="nested")
    pix = hp.lonlat_to_healpix(d[rc].to_numpy() * u.deg, d[dc].to_numpy() * u.deg)
    nights = np.floor(d[lc].to_numpy() - 0.5)                 # Chile nights: MJD - 0.5
    agg = pd.DataFrame(dict(pix=pix, night=nights)).groupby("pix").agg(n_obj=("night", "size"), n_nights=("night", "nunique"))
    lon, lat = hp.healpix_to_lonlat(agg.index.to_numpy())
    agg["ra"], agg["dec"] = lon.to_value(u.deg), lat.to_value(u.deg)
    rep.update(status="ok", objects_in_lookback=int(len(d)), mjd_min=float(d[lc].min()), mjd_max=float(d[lc].max()),
               nights_total=int(np.unique(nights).size),
               pixels={int(k): dict(n_obj=int(r.n_obj), n_nights=int(r.n_nights), ra=round(float(r.ra), 2),
                                    dec=round(float(r.dec), 2)) for k, r in agg.iterrows()},
               active_pixels_nside8=[int(k) for k, r in agg.iterrows() if r.n_nights >= 3])
    # API shape for the scoring adapter, from one object of the sample (unrelated to any listed star)
    oc = col(d, ["oid", "objectId", "diaObjectId", "object_id"])
    rep["oid_col"] = oc
    if oc is not None and len(d):
        oid = str(d[oc].iat[0])
        for name, fn in (("detections", a.query_detections), ("forced", a.query_forced_photometry),
                         ("non_detections", a.query_non_detections)):
            try:
                x = fn(oid=oid, survey="lsst", format="pandas")
                rep[f"{name}_columns"] = list(x.columns); rep[f"{name}_rows"] = int(len(x))
            except Exception as ex:
                rep[f"{name}_error"] = repr(ex)[:300]
        try:
            x = a.query_objects(survey="lsst", ra=float(d[rc].iat[0]), dec=float(d[dc].iat[0]), radius=30.0,
                                format="pandas")
            rep["cone_rows"] = int(len(x)); rep["cone_ok"] = True
        except Exception as ex:
            rep["cone_error"] = repr(ex)[:300]
    json.dump(rep, open(out, "w"), indent=1)


if __name__ == "__main__":
    try:
        main(sys.argv[1])
    except Exception:
        traceback.print_exc()
        json.dump(dict(status="fail", error=traceback.format_exc()[-1500:]), open(sys.argv[1], "w"), indent=1)
