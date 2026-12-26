"""Probe 2 (read-only, aggregates only): ZTF image counts for a 0.5 deg patch at Uranus L4 and L5 per season; Gaia CDN page text; anonymous Gaia TAP timing and row limits for vari_unsupervised."""
import csv, io, json, sys, time, urllib.parse, urllib.request
import numpy as np
sys.path.insert(0, ".")
from l5.geom import _hel, rot, radec, earth_helio, elongation

IBE = "https://irsa.ipac.caltech.edu/ibe"
UA = {"User-Agent": "searchchev-probe/1.0"}
def get(url, timeout=120):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()

def lpoint(jd, sign):
    r, v = _hel("uranus", jd); r, v = np.atleast_2d(r)[0], np.atleast_2d(v)[0]
    return rot(np.cross(r, v), sign * np.pi / 3, r)

def opp(year, sign):
    from astropy.time import Time
    if sign > 0:  # L4 oppositions fall near the new year: search 1 Jul (y-1) to 1 Jul (y)
        jds = np.arange(Time(f"{year-1}-07-01").jd, Time(f"{year}-07-01").jd, 1.0)
    else:
        jds = np.arange(Time(f"{year}-01-01").jd, Time(f"{year}-12-31").jd, 1.0)
    el = np.array([elongation(j, lpoint(j, sign)) for j in jds])
    return float(jds[int(np.argmax(el))])

def radec_at(jd, sign):
    e, _ = earth_helio(jd); ra, dec, _ = radec(lpoint(jd, sign) - np.atleast_2d(e)[0]); return ra[0], dec[0]

res = {}
for name, sign in (("L4", +1), ("L5", -1)):
    for y in (range(2019, 2027) if sign > 0 else range(2018, 2027)):
        try:
            jd0 = opp(y, sign); rows = {}
            for dt in range(-60, 61, 6):
                jd = jd0 + dt; ra, dec = radec_at(jd, sign)
                where = urllib.parse.quote(f"obsjd BETWEEN {jd - 3} AND {jd + 3} AND filtercode IN ('zr','zg')")
                txt = ""
                for attempt in range(3):
                    try:
                        txt = get(f"{IBE}/search/ztf/products/sci?POS={ra},{dec}&SIZE=0.8&ct=csv&columns=obsjd,ra,dec,field,ccdid,qid,filtercode,filefracday&WHERE={where}", timeout=60).decode()
                        break
                    except Exception:
                        time.sleep(5 * (attempt + 1))
                for d in csv.DictReader(io.StringIO(txt)):
                    try:
                        tj = float(d["obsjd"]); pra, pdec = radec_at(tj, sign)
                        dra = ((float(d["ra"]) - pra + 180) % 360 - 180) * np.cos(np.radians(pdec))
                        if abs(dra) < 0.68 and abs(float(d["dec"]) - pdec) < 0.68:  # quadrant (0.43 half) touches the 0.5 deg patch
                            rows[(d["filefracday"], d["field"], d["ccdid"], d["qid"], d["filtercode"])] = d
                    except (KeyError, ValueError):
                        pass
                time.sleep(0.4)
            t = np.array([float(d["obsjd"]) for d in rows.values()])
            ex = len({(d["filefracday"]) for d in rows.values() if abs(float(d["obsjd"]) - jd0) <= 20})
            rec = {"opp_jd": jd0, "dec": round(radec_at(jd0, sign)[1], 1)}
            for w in (20, 30, 60):
                m = np.abs(t - jd0) <= w
                rec[f"quads_{w}"] = int(m.sum()); rec[f"nights_{w}"] = len(set(np.floor(t[m] - 0.5)))
            rec["exposures_20"] = ex
        except Exception as e:
            rec = {"error": repr(e)[:200]}
        res[f"{name}_{y}"] = rec
        print(name, y, rec, flush=True)

# Gaia CDN: show what the pages return
for url in ("https://cdn.gea.esac.esa.int/Gaia/", "https://cdn.gea.esac.esa.int/Gaia/gdr4/"):
    try:
        b = get(url, 60); print("CDN", url, len(b), b[:600].decode(errors="replace").replace("\n", " "), flush=True)
    except Exception as e:
        print("CDN", url, "ERR", repr(e)[:200], flush=True)

# Gaia TAP anonymous: columns, a count over a source_id range, a 50k-row timing
from astroquery.gaia import Gaia
Gaia.ROW_LIMIT = -1
cols = []
try:
    cols = [c.name for c in Gaia.load_table("gaiadr4.vari_unsupervised").columns]
    print("COLS", cols, flush=True)
except Exception as e:
    print("TAP_COLS_ERR", repr(e)[:300], flush=True)
sel = ", ".join(c for c in ("source_id", "model_name", "latent_coordinates") if c in cols) or "source_id"
R = "source_id BETWEEN 4000000000000000000 AND 4010000000000000000"
for label, fn, q in (("COUNT_1e16", "launch_job", f"SELECT COUNT(*) AS n FROM gaiadr4.vari_unsupervised WHERE {R}"),
                     ("ASYNC_ROWS", "launch_job_async", f"SELECT TOP 60000 {sel} FROM gaiadr4.vari_unsupervised WHERE {R}"),
                     ("SYNC_ROWS", "launch_job", f"SELECT TOP 60000 source_id FROM gaiadr4.vari_unsupervised WHERE {R}")):
    try:
        t0 = time.time(); r = getattr(Gaia, fn)(q).get_results()
        print(label, (r["n"][0] if label.startswith("COUNT") else len(r)), round(time.time() - t0, 1), "s", flush=True)
    except Exception as e:
        print(label, "ERR", repr(e)[:300], flush=True)
print("RESULT_PROBE2", json.dumps(res))
