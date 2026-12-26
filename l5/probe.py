"""Read-only probe for the Uranus L5 blind search and the Gaia no-login question. Prints aggregates only (no candidates exist yet)."""
import csv, io, json, sys, time, urllib.parse, urllib.request, re
import numpy as np
sys.path.insert(0, ".")
from l5.geom import l5_opposition_jd, l5_state, earth_helio, radec

IBE = "https://irsa.ipac.caltech.edu/ibe"
UA = {"User-Agent": "searchchev-probe/1.0"}

def get(url, timeout=120, nbytes=None):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read(nbytes) if nbytes else r.read()

out = {}

# 1. ZTF images along the L5 track, per season, +-20 d and +-60 d of L5 opposition
seasons = {}
for y in range(2018, 2027):
    try:
        jd0, el = l5_opposition_jd(y)
        rows = {}
        for dt in range(-60, 61, 15):
            jd = jd0 + dt
            r, _ = l5_state(jd); e, _ = earth_helio(jd)
            ra, dec, _ = radec(r - np.atleast_2d(e)[0])
            where = urllib.parse.quote(f"obsjd BETWEEN {jd - 8} AND {jd + 8} AND filtercode IN ('zr','zg')")
            txt = get(f"{IBE}/search/ztf/products/sci?POS={ra[0]},{dec[0]}&SIZE=0.05&ct=csv&WHERE={where}").decode()
            for d in csv.DictReader(io.StringIO(txt)):
                try:
                    tj = float(d["obsjd"]); rr, _ = l5_state(tj); ee, _ = earth_helio(tj)
                    pra, pdec, _ = radec(rr - np.atleast_2d(ee)[0])
                    dra = ((float(d["ra"]) - pra[0] + 180) % 360 - 180) * np.cos(np.radians(pdec[0]))
                    if np.hypot(dra, float(d["dec"]) - pdec[0]) < 0.42:
                        rows[(d["filefracday"], d["field"], d["ccdid"], d["qid"], d["filtercode"])] = d
                except (KeyError, ValueError):
                    pass
            time.sleep(0.5)
        t = np.array([float(d["obsjd"]) for d in rows.values()])
        f = np.array([d["filtercode"] for d in rows.values()])
        nights = lambda m: len(set(np.floor(t[m] - 0.5)))
        w20 = np.abs(t - jd0) <= 20; w60 = np.abs(t - jd0) <= 60
        seasons[y] = {"opp_jd": jd0, "n_img_60": int(w60.sum()), "n_img_20": int(w20.sum()),
                      "n_zr_20": int((w20 & (f == "zr")).sum()), "n_zg_20": int((w20 & (f == "zg")).sum()),
                      "nights_20": nights(w20), "nights_60": nights(w60)}
        if rows and "sample" not in out:
            out["sample"] = next(iter(rows.values()))
            out["columns"] = list(out["sample"].keys())
    except Exception as ex:
        seasons[y] = {"error": repr(ex)[:200]}
    print(y, seasons[y], flush=True)
out["seasons"] = seasons

# 2. Can a difference image and a science image be fetched in full? Header keys?
try:
    d = out["sample"]; ffd = d["filefracday"]
    base = (f"{IBE}/data/ztf/products/sci/{ffd[:4]}/{ffd[4:8]}/{ffd[8:]}/"
            f"ztf_{ffd}_{int(d['field']):06d}_{d['filtercode']}_c{int(d['ccdid']):02d}_{d['imgtypecode']}_q{d['qid']}_")
    from astropy.io import fits
    for prod in ("scimrefdiffimg.fits.fz", "sciimg.fits", "diffimgpsf.fits"):
        t0 = time.time()
        try:
            b = get(base + prod, timeout=300)
            with fits.open(io.BytesIO(b)) as h:
                info = [(type(x).__name__, getattr(x, "shape", None)) for x in h]
                hdr = h[1].header if len(h) > 1 and h[0].data is None else h[0].header
                keys = {k: hdr.get(k) for k in ("MAGZP", "MAGZPUNC", "SEEING", "SCISEE", "DIFFMLIM", "MAGLIM", "CTYPE1", "PV1_1", "A_ORDER", "OBSMJD", "EXPTIME", "GAIN")}
            out[prod] = {"bytes": len(b), "sec": round(time.time() - t0, 1), "hdus": info, "keys": keys}
        except Exception as ex:
            out[prod] = {"error": repr(ex)[:200]}
        print(prod, out[prod], flush=True)
except Exception as ex:
    out["download"] = repr(ex)[:200]

# 3. Horizons: osculating elements of the two known Uranus Trojans
from astroquery.jplhorizons import Horizons
for tgt in ("2014 YX49", "2011 QF99"):
    try:
        el = Horizons(id=tgt, id_type="designation", location="@sun", epochs=2461000.5).elements()
        out[tgt] = {k: float(el[k][0]) for k in ("a", "e", "incl", "Q", "q")}
        vec = Horizons(id=tgt, id_type="designation", location="@sun", epochs=2461000.5).vectors()
        out[tgt]["r_now"] = float(np.sqrt(vec["x"][0]**2 + vec["y"][0]**2 + vec["z"][0]**2))
        print(tgt, out[tgt], flush=True)
    except Exception as ex:
        out["horizons_" + tgt] = repr(ex)[:200]

# 4. JPL small-body identification service reachable?
try:
    q = urllib.parse.urlencode({"sb-kind": "a", "mpc-code": "I41", "obs-time": "2025-09-06_06:00:00", "fov-ra-center": "00-00-00", "fov-dec-center": "M01-00-00", "fov-ra-hwidth": "0.2", "fov-dec-hwidth": "0.2"})
    js = json.loads(get("https://ssd-api.jpl.nasa.gov/sb_ident.api?" + q))
    out["sbident"] = {"keys": list(js.keys())[:10], "n_first_pass": js.get("n_first_pass"), "n_second_pass": js.get("n_second_pass")}
except Exception as ex:
    out["sbident"] = {"error": repr(ex)[:200]}
print("sbident", out["sbident"], flush=True)

# 5. Gaia DR4: public bulk files on the CDN for vari_unsupervised? anonymous TAP limits?
gaia = {}
for url in ("https://cdn.gea.esac.esa.int/Gaia/", "https://cdn.gea.esac.esa.int/Gaia/gdr4/",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/", "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/vari_unsupervised/"):
    try:
        txt = get(url, timeout=60).decode(errors="replace")
        links = re.findall(r'href="([^"?]+)"', txt)
        gaia[url] = {"n_links": len(links), "links": links[:40]}
    except Exception as ex:
        gaia[url] = {"error": repr(ex)[:150]}
    print(url, gaia[url], flush=True)
out["gaia_cdn"] = gaia
print("RESULT_PROBE", json.dumps(out, default=str))
