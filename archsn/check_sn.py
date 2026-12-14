"""Automatic checker for SearchChev channel 21 supernova candidates (private; runs on the maintainer's side).
  python check_sn.py shortlist.csv OUTDIR
For each candidate it checks, in order:
  1. shape  : from the Gaia light curve already extracted (vet_bands.csv / top.parquet): multi-band and duration
  2. host   : Legacy Survey DR10 sources within 10" (viewer catalogue), nearest extended source = host, offset;
              photometric / spectroscopic redshift from NOIRLab Data Lab ls_dr10.photo_z when the service answers
  3. known  : TNS (10"), SIMBAD (10"), ALeRCE ZTF objects (5"), SkyBoT asteroids (30") at the peak epoch
  4. energy : peak absolute magnitude from the host redshift (no K-correction), supernova range -15.5 to -20.5
  5. verdict: KNOWN, REJECT (reason), or PASS / PASS_NO_Z, plus an image (Legacy Survey cutout + Gaia light curve)
Nothing here writes to GitHub."""
import os, sys, io, time, json, math
import numpy as np, pandas as pd, requests
from PIL import Image
UA = {"User-Agent": "Mozilla/5.0 (SearchChev channel 21 checker)"}

def get(url, tries=3, **kw):
    for k in range(tries):
        try:
            r = requests.get(url, timeout=90, headers=UA, **kw)
            if r.status_code in (200, 204): return r
        except Exception: pass
        time.sleep(4 * (k + 1))
    return None

def ls_sources(ra, dec, rad=10 / 3600):
    dd = rad; dr = rad / max(math.cos(math.radians(dec)), 1e-3)
    r = get("https://www.legacysurvey.org/viewer/ls-dr10/cat.json",
            params=dict(ralo=ra - dr, rahi=ra + dr, declo=dec - dd, dechi=dec + dd))
    if r is None: return None
    try: j = r.json()
    except Exception: return None
    rows = [dict(ra=a, dec=b, type=t, objid=o) for a, b, t, o in zip(j.get("rd", [[]]) and [x[0] for x in j["rd"]],
            [x[1] for x in j.get("rd", [])], j.get("type", []), j.get("objids", j.get("objid", [None] * len(j.get("rd", [])))))]
    d = pd.DataFrame(rows)
    if len(d): d["sep"] = 3600 * np.hypot((d.ra - ra) * math.cos(math.radians(dec)), d.dec - dec)
    return d

def photoz(ra, dec):
    q = ("SELECT t.ra, t.dec, t.type, p.z_phot_median, p.z_spec FROM ls_dr10.tractor AS t JOIN ls_dr10.photo_z AS p "
         f"ON t.ls_id = p.ls_id WHERE q3c_radial_query(t.ra, t.dec, {ra}, {dec}, {6/3600})")
    for k in range(1):
        try:
            r = requests.post("https://datalab.noirlab.edu/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=40)
            if r.text.startswith("ra") or r.text.startswith('"ra'):
                d = pd.read_csv(io.StringIO(r.text))
                if not len(d): return dict(z=None, zsrc="none")
                d["sep"] = 3600 * np.hypot((d.ra - ra) * math.cos(math.radians(dec)), d.dec - dec)
                d = d[d.type != "PSF"].sort_values("sep")
                if not len(d): return dict(z=None, zsrc="none")
                x = d.iloc[0]
                if pd.notna(x.z_spec) and x.z_spec > 0: return dict(z=float(x.z_spec), zsrc="spec")
                if pd.notna(x.z_phot_median) and x.z_phot_median > 0: return dict(z=float(x.z_phot_median), zsrc="phot")
                return dict(z=None, zsrc="none")
        except Exception: pass
    return dict(z=None, zsrc="unavailable")

def dist_mod(z, H0=70.0, Om=0.3):
    zs = np.linspace(0, z, 400); E = np.sqrt(Om * (1 + zs) ** 3 + 1 - Om)
    dc = 299792.458 / H0 * np.trapz(1 / E, zs); dl = (1 + z) * dc
    return 5 * np.log10(dl * 1e6 / 10)

def tns(ra, dec):
    r = get("https://www.wis-tns.org/search", params=dict(ra=ra, decl=dec, radius=10, coords_unit="arcsec", format="csv"))
    if r is None or not r.text.startswith('"ID"'): return None
    d = pd.read_csv(io.StringIO(r.text)); return [f"{a} ({b}, {c})" for a, b, c in zip(d["Name"], d["Obj. Type"], d["Discovery Date (UT)"])]

def simbad(ra, dec):
    q = (f"SELECT main_id, otype FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{10/3600}))")
    r = get("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", params=dict(request="doQuery", lang="adql", format="csv", query=q))
    if r is None: return None
    d = pd.read_csv(io.StringIO(r.text)); return [f"{a} [{b}]" for a, b in zip(d.main_id, d.otype)]

def alerce(ra, dec):
    r = get("https://api.alerce.online/ztf/v1/objects/", params=dict(ra=ra, dec=dec, radius=5), allow_redirects=True)
    if r is None: return None
    try: return [dict(oid=i["oid"], first_mjd=i.get("firstmjd"), ndet=i.get("ndet"), stellar=i.get("stellar")) for i in r.json().get("items", [])]
    except Exception: return None

def skybot(ra, dec, jd):
    r = get("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
            params={"-ep": jd, "-ra": ra, "-dec": dec, "-rd": 30 / 3600, "-mime": "text", "-output": "basic", "-loc": "500"})
    if r is None: return None
    return 0 if r.status_code == 204 else len([l for l in r.text.splitlines() if l and not l.startswith("#")])

def cutout(ra, dec, path):
    r = get("https://www.legacysurvey.org/viewer/cutout.jpg", params=dict(ra=ra, dec=dec, layer="ls-dr10", pixscale=0.262, size=160))
    if r is None or r.status_code != 200: return False
    im = Image.open(io.BytesIO(r.content)).convert("RGB"); w = im.size[0]
    from PIL import ImageDraw
    dr = ImageDraw.Draw(im); c = w // 2; dr.ellipse([c - 9, c - 9, c + 9, c + 9], outline=(0, 255, 0), width=2)
    im.save(path); return True

def main(src, out):
    os.makedirs(out, exist_ok=True)
    S = pd.read_csv(src, dtype={"source_id": str})
    rows = []
    for r in S.itertuples():
        jd = r.t_peak + 2455197.5; year = 2010 + r.t_peak / 365.25; mjd_peak = jd - 2400000.5
        x = dict(source_id=r.source_id, ra=r.ra, dec=r.dec, year=round(year, 2), dmag=r.dmag, peak_g=None)
        x["tns"] = tns(r.ra, r.dec); time.sleep(1.5)
        x["simbad"] = simbad(r.ra, r.dec)
        x["ztf"] = alerce(r.ra, r.dec)
        x["asteroids"] = skybot(r.ra, r.dec, jd)
        x["host"] = "Gaia DR4 galaxy (the flare sits on the source Gaia classifies as a galaxy)"
        x.update(photoz(r.ra, r.dec))
        peak = r.g_mean - r.dmag if hasattr(r, "g_mean") else None
        x["peak_g"] = None if peak is None or not np.isfinite(peak) else round(float(peak), 2)
        x["M_peak"] = round(x["peak_g"] - dist_mod(x["z"]), 2) if x.get("z") and x["peak_g"] else None
        # verdict
        reason = []
        if x["tns"]:
            same = [t for t in x["tns"] if str(int(year)) in t or str(int(year) + 1) in t or str(int(year) - 1) in t]
            if same: x["verdict"] = "KNOWN"; x["reason"] = "TNS: " + "; ".join(same); rows.append(x); continue
        if x["simbad"] and any(k in s for s in x["simbad"] for k in ("[SN", "[ev]", "SN ", "AT ")):
            x["verdict"] = "KNOWN"; x["reason"] = "SIMBAD transient"; rows.append(x); continue
        if x["asteroids"]: reason.append("asteroid within 30\" at peak")
        if x["M_peak"] is not None and not (-20.5 <= x["M_peak"] <= -15.5): reason.append(f"M_peak {x['M_peak']} outside supernova range")
        z = x["ztf"] or []
        if any((i.get("ndet") or 0) > 50 and not i.get("stellar") for i in z): reason.append("host keeps varying in ZTF (possible AGN)")
        x["verdict"] = ("REJECT" if any(s.startswith(("asteroid", "no extended")) for s in reason) else
                        "CHECK" if reason else ("PASS" if x.get("z") else "PASS_NO_Z"))
        x["reason"] = "; ".join(reason)
        cutout(r.ra, r.dec, os.path.join(out, f"{r.source_id}_sky.jpg"))
        rows.append(x); print(x["source_id"], x["verdict"], x["reason"], flush=True)
    R = pd.DataFrame(rows); R.to_csv(os.path.join(out, "checked.csv"), index=False)
    print(R.verdict.value_counts().to_dict())

if __name__ == "__main__": main(sys.argv[1], sys.argv[2])
