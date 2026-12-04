"""vet_cat.py - catalogue checks for the uc_wd.py candidates.

Gaia DR3 astrometry/photometry and neighbours within 8" (ESA TAP), Gentile Fusillo 2021 Pwd (VizieR), SIMBAD (TAP),
VSX (live API, 30"), ALeRCE (ZTF objects within 3" and light-curve classifier), every VizieR catalogue within 5"
(mirror vizier.idia.ac.za), van Roestel ZTF eclipsing-WD list (local copy), Gaia DR4 phot_variable_flag via
gaiadr4.dr3_neighbourhood (ARI TAP).
usage: python vet_cat.py cands.csv out.json
"""
import sys, os, re, json, time, math
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZ = "https://vizier.idia.ac.za/viz-bin/"
SURVEYS = set("I/220 I/239 I/243 I/246 I/252 I/259 I/284 I/289 I/297 I/305 I/311 I/317 I/319 I/329 I/337 I/339 I/340 "
              "I/345 I/347 I/350 I/352 I/353 I/354 I/355 I/356 I/357 I/360 II/246 II/281 II/292 II/294 II/311 II/312 "
              "II/319 II/328 II/335 II/336 II/349 II/358 II/363 II/365 II/367 II/371 II/379 II/381 II/389 III/279 "
              "III/283 IV/38 IV/39 V/147 V/154".split())


def get(url, tries=3, **kw):
    for k in range(tries):
        try:
            r = requests.get(url, timeout=120, **kw)
            if r.status_code == 200:
                return r
        except Exception:
            pass
        time.sleep(5)
    return None


def tap(url, q):
    r = get(url, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    if r is None:
        return None
    import io
    return pd.read_csv(io.StringIO(r.text))


def one(c):
    o = dict(source_id=int(c.source_id))
    g = tap(ESA, f"SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_over_error,ruwe,pmra,pmdec,"
                 f"DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{c.ra},{c.dec}))*3600 AS sep FROM gaiadr3.gaia_source "
                 f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{c.ra},{c.dec},{8/3600}))")
    if g is not None:
        t = g[g.source_id == c.source_id]
        if len(t):
            o.update({k: (None if pd.isna(v) else float(v)) for k, v in t.iloc[0].items() if k not in ("source_id", "ra", "dec", "sep")})
        nb = g[g.source_id != c.source_id]
        o["neighbours"] = nb[["source_id", "sep", "phot_g_mean_mag"]].round(3).to_dict("records")
    else:
        o["gaia_error"] = True
    r = get(VIZ + "asu-tsv", params={"-source": "J/MNRAS/508/3877/maincat", "-c": f"{c.ra} {c.dec}", "-c.rs": 2,
                                     "-out": "GaiaEDR3,Pwd,TeffH,loggH,TeffHe,chi2H,chi2He"})
    if r is not None:
        L = [l for l in r.text.splitlines() if l and not l.startswith("#")]
        if len(L) > 3:
            o["gf21"] = dict(zip(L[0].split("\t"), L[3].split("\t")))
    s = tap(SIMBAD, f"SELECT b.main_id,b.otype,b.sp_type,DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{c.ra},{c.dec}))*3600 AS sep "
                    f"FROM basic b WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{c.ra},{c.dec},{10/3600}))")
    o["simbad"] = None if s is None else s.round(2).astype(str).to_dict("records")
    v = get("https://vsx.aavso.org/index.php", params=dict(view="api.list", ra=c.ra, dec=c.dec, radius=30/3600, format="json"))
    try:
        vv = v.json().get("VSXObjects", {}) if v is not None else None
        o["vsx"] = None if v is None else (vv.get("VSXObject", []) if isinstance(vv, dict) else [])
    except Exception:
        o["vsx"] = "parse_error:" + (v.text[:100] if v is not None else "")
    a = get("https://api.alerce.online/ztf/v1/objects/", params=dict(ra=c.ra, dec=c.dec, radius=3))
    try:
        items = a.json()["items"]
        o["alerce"] = [dict(oid=i["oid"], ndet=i["ndet"], cls=i.get("class"), prob=i.get("probability"), classifier=i.get("classifier"))
                       for i in items]
        for it in o["alerce"]:
            p = get(f"https://api.alerce.online/ztf/v1/objects/{it['oid']}/probabilities")
            if p is not None:
                top = [x for x in p.json() if x.get("ranking") == 1]
                it["top"] = [(x["classifier_name"], x["class_name"], round(x["probability"], 2)) for x in top]
    except Exception:
        o["alerce"] = "ERROR"
    z = get(VIZ + "VizieR-4", params={"-c": f"{c.ra:.6f} {c.dec:+.6f}", "-c.rs": 5, "-out.max": 3})
    if z is not None:
        ids = set(re.findall(r"\b(?:J/[A-Za-z+]+/\d+/[\w.]+|(?:I|II|III|IV|V|VI|VII|VIII|IX|B)/\d+)", z.text))
        o["vizier"] = sorted({i for i in ids if not any(i == s or i.startswith(s + "/") for s in SURVEYS)})
    else:
        o["vizier"] = "ERROR"
    vr = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data_vanroestel_ewd.csv"))
    sep = 3600 * np.hypot((vr.ra - c.ra) * np.cos(np.radians(c.dec)), vr.dec - c.dec)
    o["vanroestel"] = vr.iloc[int(np.argmin(sep))].astype(str).to_dict() if sep.min() < 5 else None
    d = tap(ARI, f"SELECT n.source_id AS dr4_id,n.angular_distance,s.phot_variable_flag,s.phot_g_mean_mag "
                 f"FROM gaiadr4.dr3_neighbourhood n JOIN gaiadr4.gaia_source s ON s.source_id=n.source_id "
                 f"WHERE n.dr3_source_id={int(c.source_id)}")
    o["dr4"] = None if d is None else d.astype(str).to_dict("records")
    print(c.source_id, flush=True)
    return o


if __name__ == "__main__":
    C = pd.read_csv(sys.argv[1])
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(one, C.itertuples()))
    json.dump(res, open(sys.argv[2], "w"), indent=1, default=str)
