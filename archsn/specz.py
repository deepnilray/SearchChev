"""SearchChev channel 21, follow-up 1: archival spectra and host redshifts for the transients reported to TNS.

For every target in specz_targets.csv (all positions already public on TNS) this collects every spectrum within
RADIUS arcsec from SDSS (DR18 SpecObj), LAMOST (VizieR catalogues), 6dFGS, 2dFGRS and DESI DR1 (SPARCL), with its
observation date when the source gives one.  Each spectrum is labelled:
  DURING  observed between the last non-detection and peak + 150 d  -> may show the transient itself
  HOST    any other date                                             -> host redshift only
Output (written to OUT): spectra.csv (one row per spectrum), hosts.csv (best redshift per target), log.txt.
Every lookup that fails is logged and marked UNAVAILABLE, never treated as "no spectrum".
"""
import sys, os, time, traceback
import numpy as np, pandas as pd

RADIUS = 3.0          # arcsec: host nucleus or the transient itself
AFTER_PEAK = 150.0    # days after peak a spectrum can still show a supernova
OUT = sys.argv[2] if len(sys.argv) > 2 else "specz_out"
os.makedirs(OUT, exist_ok=True)
LOG = open(os.path.join(OUT, "log.txt"), "w")

def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

def retry(f, n=3):
    for k in range(n):
        try: return f()
        except Exception as e:
            log("  retry", k + 1, type(e).__name__, str(e)[:200]); time.sleep(5 * (k + 1))
    raise RuntimeError("failed after retries")

def num(x):
    try: return float(np.ma.filled(x, np.nan))
    except Exception: return np.nan

def to_mjd(x):
    """MJD from a number, an ISO/date string, or a datetime; NaN if unparseable."""
    from astropy.time import Time
    try:
        v = float(x)
        return v if v > 30000 else np.nan
    except Exception: pass
    try: return Time(str(x).strip().replace("+00:00", "")[:26]).mjd
    except Exception: return np.nan

def sdss(ra, dec):
    from astroquery.sdss import SDSS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    t = retry(lambda: SDSS.query_region(SkyCoord(ra, dec, unit="deg"), radius=RADIUS * u.arcsec, spectro=True,
                                        specobj_fields=["ra", "dec", "mjd", "z", "zErr", "class", "subClass", "plate",
                                                        "fiberID", "specObjID", "survey"], data_release=18))
    if t is None: return []
    low = {c.lower(): c for c in t.colnames}      # SDSS may return column names in a different case
    g = lambda r, k: r[low[k.lower()]]
    return [dict(source="SDSS", ra_s=g(r, "ra"), dec_s=g(r, "dec"), mjd=num(g(r, "mjd")), z=num(g(r, "z")),
                 cls=f'{g(r, "class")} {g(r, "subClass")}'.strip(),
                 id=f'{g(r, "plate")}-{g(r, "mjd")}-{g(r, "fiberID")}',
                 sep=3600 * float(np.hypot((g(r, "ra") - ra) * np.cos(np.radians(dec)), g(r, "dec") - dec)))
            for r in t]

VIZ = {  # catalogue: (redshift column, date column or None, class column or None, id column)
    "V/164/dr5": ("z", "Date", "Class", "ObsID"),
    "V/153/dr4": ("z", "Date", "Class", "ObsID"),
    "VII/259/6dfgs": ("cz", None, None, "6dFGS"),
    "VII/250/2dfgrs": ("z", None, None, "Name"),
}

def vizier(ra, dec):
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    out = []
    for cat, (zc, dc, cc, ic) in VIZ.items():
        try:
            res = retry(lambda: Vizier(columns=["**", "_r"], row_limit=50).query_region(
                SkyCoord(ra, dec, unit="deg"), radius=RADIUS * u.arcsec, catalog=cat))
        except Exception:
            out.append(dict(source=cat, status="UNAVAILABLE")); continue
        for tab in res:
            cols = tab.colnames
            log("   ", cat, "columns:", ",".join(cols[:60]))
            for r in tab:
                z = num(r[zc]) if zc in cols else np.nan
                if zc == "cz": z = z / 299792.458
                mjd = np.nan
                for alt in ([dc] if dc else []) + ["MJD", "mjd", "LMJD", "ObsDate", "obsdate", "Date", "Obs.date"]:
                    if mjd != mjd and alt in cols and not np.ma.is_masked(r[alt]):
                        mjd = to_mjd(r[alt])
                sep = np.nan
                if "_r" in cols:   # convert using the column's own unit (VizieR default is arcmin)
                    un = str(tab["_r"].unit or "arcmin")
                    sep = num(r["_r"]) * {"arcsec": 1, "arcmin": 60, "deg": 3600}.get(un, 60)
                out.append(dict(source=cat, mjd=mjd, z=z,
                                cls=str(r[cc]) if cc and cc in cols else "", id=str(r[ic]) if ic in cols else "",
                                sep=sep))
    return out

def desi(ra, dec):
    from sparcl.client import SparclClient
    c = SparclClient()
    d = RADIUS / 3600.0
    cosd = np.cos(np.radians(dec))
    res = retry(lambda: c.find(outfields=["sparcl_id", "ra", "dec", "redshift", "spectype", "data_release",
                                           "specid", "dateobs"],
                               constraints={"ra": [ra - d / cosd, ra + d / cosd], "dec": [dec - d, dec + d],
                                            "data_release": ["DESI-DR1"]}, limit=50))
    out = []
    for r in res.records:
        sep = 3600 * float(np.hypot((r["ra"] - ra) * cosd, r["dec"] - dec))
        if sep > RADIUS: continue            # the box constraint also admits corners up to 1.41*RADIUS
        out.append(dict(source="DESI-DR1", ra_s=r["ra"], dec_s=r["dec"], mjd=to_mjd(r.get("dateobs")), z=num(r["redshift"]),
                        cls=str(r["spectype"]), id=str(r["sparcl_id"]), sep=sep))
    return out

def main():
    T = pd.read_csv(sys.argv[1], dtype={"source_id": str})
    rows = []
    for t in T.itertuples():
        log(f"== {t.tns_name} {t.ra:.6f} {t.dec:.6f}")
        for name, fn in (("SDSS", sdss), ("VizieR", vizier), ("DESI", desi)):
            try:
                got = fn(t.ra, t.dec)
                if not got: got = [dict(source=name, status="NONE")]
            except Exception as e:
                log("  ", name, "UNAVAILABLE", type(e).__name__, str(e)[:200]); got = [dict(source=name, status="UNAVAILABLE")]
            for g in got:
                g.setdefault("status", "OK"); g.update(tns_name=t.tns_name, source_id=t.source_id)
                m = g.get("mjd", np.nan)
                if g["status"] == "OK":
                    g["when"] = ("DURING" if (m == m and t.mjd_nondet <= m <= t.mjd_peak + AFTER_PEAK)
                                 else "DATE_UNKNOWN" if m != m else "HOST")
                    if m == m: g["days_from_peak"] = round(m - t.mjd_peak, 1)
                rows.append(g); log("  ", {k: g.get(k) for k in ("source", "status", "when", "mjd", "z", "cls", "id")})
    S = pd.DataFrame(rows); S.to_csv(os.path.join(OUT, "spectra.csv"), index=False)
    ok = S[(S.status == "OK") & S.z.notna() & (S.z > -0.01)] if "z" in S else S.iloc[:0]
    if not len(ok): ok = pd.DataFrame({"tns_name": [], "z": [], "source": []})
    H = ok.sort_values("source").groupby("tns_name").agg(z=("z", "median"), n_spec=("z", "size"),
                                                        sources=("source", lambda s: "+".join(sorted(set(s)))))
    H.to_csv(os.path.join(OUT, "hosts.csv"))
    D = S[S.get("when", pd.Series(dtype=str)) == "DURING"] if "when" in S else S.iloc[:0]
    log(f"SUMMARY targets={len(T)} with_redshift={len(H)} spectra_during_flare={len(D)}")
    if len(D): log(D[["tns_name", "source", "id", "mjd", "days_from_peak", "z", "cls"]].to_string())

if __name__ == "__main__":
    try: main()
    except Exception:
        log(traceback.format_exc()); raise
