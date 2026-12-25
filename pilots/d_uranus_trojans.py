"""Pilot D: known-orbit stacks of the two known Uranus Trojans in ZTF science-image cutouts. Aggregate output only."""
import csv, io, json, time, urllib.parse, urllib.request
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astroquery.jplhorizons import Horizons
from astropy.stats import sigma_clip

IBE = "https://irsa.ipac.caltech.edu/ibe"

def get(url, timeout=120):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "pilot/1.0"}), timeout=timeout) as r:
        return r.read()

def season(target):
    eph = Horizons(id=target, id_type="smallbody", location="I41",
                   epochs={"start": "2019-01-01", "stop": "2026-11-30", "step": "1d"}).ephemerides()
    jd = np.array(eph["datetime_jd"], float); dec = np.array(eph["DEC"], float)
    ra = np.degrees(np.unwrap(np.radians(np.array(eph["RA"], float))))
    el = np.array(eph["elong"]); V = np.array(eph["V"]) if "V" in eph.colnames else np.full(len(jd), np.nan)
    ok = (el > 110) & (dec > -25)
    # choose the observing season (contiguous block) with the most days, latest first
    blocks, cur = [], []
    for i in np.where(ok)[0]:
        if cur and i != cur[-1] + 1:
            blocks.append(cur); cur = []
        cur.append(i)
    if cur: blocks.append(cur)
    best = max(blocks, key=len)
    return jd, ra, dec, V, best

def images_on_track(jd, ra, dec, idx):
    rows = {}
    where = urllib.parse.quote(f"filtercode='zr' AND obsjd BETWEEN {jd[idx[0]]} AND {jd[idx[-1]]}")
    for i in idx[:: max(1, len(idx) // 6)]:
        txt = get(f"{IBE}/search/ztf/products/sci?POS={ra[i] % 360},{dec[i]}&SIZE=1.5&ct=csv&WHERE={where}").decode()
        for d in csv.DictReader(io.StringIO(txt)):
            rows[(d["filefracday"], d["field"], d["ccdid"], d["qid"], d["filtercode"])] = d
        time.sleep(1)
    keep = []
    for d in rows.values():
        try:
            t = float(d["obsjd"])
            if t < jd[0] or t > jd[-1]:
                continue
            pra = np.interp(t, jd, ra) % 360; pdec = np.interp(t, jd, dec)
            dra = ((float(d["ra"]) - pra + 180) % 360 - 180) * np.cos(np.radians(pdec))
            if abs(dra) < 0.4 and abs(float(d["dec"]) - pdec) < 0.4:
                keep.append((t, d))
        except (KeyError, ValueError):
            pass
    keep.sort(key=lambda x: x[0])
    return keep

def cutout(d, pra, pdec):
    ffd = d["filefracday"]
    url = (f"{IBE}/data/ztf/products/sci/{ffd[:4]}/{ffd[4:8]}/{ffd[8:]}/"
           f"ztf_{ffd}_{int(d['field']):06d}_{d['filtercode']}_c{int(d['ccdid']):02d}_{d['imgtypecode']}_q{d['qid']}_sciimg.fits"
           f"?center={pra},{pdec}&size=60arcsec&gzip=false")
    with fits.open(io.BytesIO(get(url))) as h:
        img = np.asarray(h[0].data, float); hdr = h[0].header
    x, y = WCS(hdr).world_to_pixel_values(pra, pdec)
    xi, yi = int(round(float(x))), int(round(float(y)))
    st = img[yi - 15:yi + 16, xi - 15:xi + 16]
    if yi < 15 or xi < 15 or st.shape != (31, 31) or not np.isfinite(st).all():
        return None, None
    zp = hdr.get("MAGZP", 26.0)
    st = (st - np.median(st)) * 10 ** (-0.4 * (zp - 25.0))
    sig = 1.4826 * np.median(np.abs(st - np.median(st)))
    return st, sig

res = {}
for target in ("2014 YX49", "2011 QF99"):
    out = {}
    try:
        jd, ra, dec, V, idx = season(target)
        out["season_days"] = len(idx); out["V_median"] = float(np.nanmedian(V[idx]))
        keep = images_on_track(jd, ra, dec, idx)
        out["zr_images_on_track"] = len(keep)
        sel = [keep[i] for i in np.unique(np.linspace(0, len(keep) - 1, min(200, len(keep))).astype(int))] if keep else []

        def stack(offset_days):
            stamps, w, lims, errs = [], [], [], []
            for tobs, d in sel:
                tt = tobs + offset_days
                if tt < jd[0] or tt > jd[-1]:
                    continue
                pra = np.interp(tt, jd, ra) % 360; pdec = np.interp(tt, jd, dec)
                try:
                    st, sig = cutout(d, pra, pdec)
                    if st is not None and sig > 0:
                        stamps.append(st); w.append(1 / sig**2)
                        lims.append(float(d.get("maglimit") or "nan"))
                except Exception as e:
                    errs.append(repr(e)[:150])
                time.sleep(0.5)
            if not stamps:
                return None, len(stamps), lims, errs
            A = sigma_clip(np.array(stamps), sigma=4, axis=0)
            W = np.broadcast_to(np.array(w)[:, None, None], A.shape)
            S = np.ma.average(A, axis=0, weights=W).filled(0)
            yy, xx = np.mgrid[-15:16, -15:16]; rr2 = xx**2 + yy**2; ap = rr2 <= 4
            bg = S[rr2 > 64]
            noise = 1.4826 * np.median(np.abs(bg - np.median(bg))) * np.sqrt(ap.sum())
            return (float(S[ap].sum() / noise) if noise > 0 else None), len(stamps), lims, errs

        snr, n, lims, errs = stack(0.0)
        out.update({"cutouts_used": n, "stack_snr": snr, "cutout_errors": len(errs), "first_error": errs[0] if errs else None,
                    "single_maglimit_median": float(np.nanmedian(lims)) if lims else None,
                    "stack_depth_gain_mag": float(1.25 * np.log10(n)) if n else None})
        null_snr, _, _, _ = stack(3.0)
        out["null_snr_offset_3d"] = null_snr
    except Exception as e:
        out["error"] = repr(e)[:300]
    res[target] = out
    print(target, out, flush=True)

snr = res.get("2014 YX49", {}).get("stack_snr")
nul = res.get("2014 YX49", {}).get("null_snr_offset_3d")
res["PASS"] = bool(snr is not None and snr >= 5 and nul is not None and abs(nul) < 3)
print("RESULT_D", json.dumps(res, default=float, indent=1))
