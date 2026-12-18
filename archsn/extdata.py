"""SearchChev channel 21, follow-up 3 (PROOF_PLAN.md, evidence 2 and 3): host redshifts from every VizieR catalogue
and independent light curves at the flare dates, for the 42 TNS-reported transients (positions public on TNS).

usage: python extdata.py OUTDIR
OUTDIR/vizier/<source_id>.csv  every VizieR row within 3" that carries a redshift-like column
OUTDIR/ztf/<source_id>.csv     ZTF forced light curve from IRSA (objects within 1.5")
OUTDIR/neowise/<source_id>.csv NEOWISE-R single-exposure photometry from IRSA TAP within 3"
OUTDIR/asassn/<source_id>.csv  ASAS-SN Sky Patrol v2 light curve within 5"
OUTDIR/summary.csv, OUTDIR/log.txt.  A failed lookup is logged as UNAVAILABLE, never as empty.
"""
import os, sys, io, time, re, traceback
import numpy as np, pandas as pd, requests

OUT = sys.argv[1]
for d in ("vizier", "ztf", "neowise", "asassn"): os.makedirs(f"{OUT}/{d}", exist_ok=True)
LOG = open(f"{OUT}/log.txt", "w")
def log(*a):
    s = " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

def retry(f, n=3):
    for k in range(n):
        try: return f()
        except Exception as e:
            log("   retry", k + 1, type(e).__name__, str(e)[:150]); time.sleep(10 * (k + 1))
    raise RuntimeError("failed")

ZCOL = re.compile(r"^(z|z[a-z_]*|cz|RV|HRV|Vhel|[a-z_]*redshift[a-z_]*)$", re.I)

def vizier(sid, ra, dec):
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    res = retry(lambda: Vizier(columns=["**", "_r"], row_limit=-1, timeout=180).query_region(
        SkyCoord(ra, dec, unit="deg"), radius=3 * u.arcsec))
    rows = []
    for name in res.keys():
        t = res[name]
        zc = [c for c in t.colnames if ZCOL.match(c)]
        if not zc: continue
        for r in t:
            for c in zc:
                v = r[c]
                if np.ma.is_masked(v): continue
                try: v = float(v)
                except Exception: continue
                rows.append(dict(catalog=name, column=c, unit=str(t[c].unit), value=v,
                                 sep_arcsec=(float(r["_r"]) * (t["_r"].unit or u.arcmin).to(u.arcsec)) if "_r" in t.colnames else np.nan))
    d = pd.DataFrame(rows); d.to_csv(f"{OUT}/vizier/{sid}.csv", index=False)
    return len(d)

def getcsv(url, params, timeout, header):
    """GET -> DataFrame; HTTP errors and non-CSV bodies (error pages / VOTable errors) raise, a header-only CSV is a true empty."""
    r = requests.get(url, params=params, timeout=timeout)
    r.raise_for_status()
    if not r.text.lstrip().startswith(header): raise RuntimeError("unexpected response: " + r.text[:120].replace("\n", " "))
    return pd.read_csv(io.StringIO(r.text))

def ztf(sid, ra, dec):
    d = retry(lambda: getcsv("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                             dict(POS=f"CIRCLE {ra} {dec} 0.000417", FORMAT="CSV", BAD_CATFLAGS_MASK=32768), 180, "oid,"))
    d.to_csv(f"{OUT}/ztf/{sid}.csv", index=False)
    return len(d)

def neowise(sid, ra, dec):
    q = ("SELECT ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags FROM neowiser_p1bs_psd WHERE "
         f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.000833))=1")
    d = retry(lambda: getcsv("https://irsa.ipac.caltech.edu/TAP/sync",
                             dict(QUERY=q, FORMAT="csv", LANG="ADQL", REQUEST="doQuery"), 400, "ra,"))
    d.to_csv(f"{OUT}/neowise/{sid}.csv", index=False)
    return len(d)

def asassn(sid, ra, dec):
    from pyasassn.client import SkyPatrolClient
    c = retry(lambda: SkyPatrolClient())
    s = retry(lambda: c.cone_search(ra_deg=ra, dec_deg=dec, radius=5 / 3600, catalog="master_list", download=True))
    d = s.data if s is not None else pd.DataFrame()  # None = no sources in cone (pyasassn); any other failure raises
    d.to_csv(f"{OUT}/asassn/{sid}.csv", index=False)
    return len(d)

def main():
    T = pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else "archsn/specz_targets.csv", dtype={"source_id": str})
    S = []
    for t in T.itertuples():
        row = dict(tns_name=t.tns_name, source_id=t.source_id)
        for name, fn in (("vizier", vizier), ("ztf", ztf), ("neowise", neowise), ("asassn", asassn)):
            try: row[name] = fn(t.source_id, t.ra, t.dec)
            except Exception as e:
                row[name] = "UNAVAILABLE"; log("  ", t.tns_name, name, "UNAVAILABLE", type(e).__name__, str(e)[:150])
        log(row); S.append(row)
    pd.DataFrame(S).to_csv(f"{OUT}/summary.csv", index=False)
    log("SUMMARY done", len(S))

if __name__ == "__main__":
    try: main()
    except Exception: log(traceback.format_exc()); raise
