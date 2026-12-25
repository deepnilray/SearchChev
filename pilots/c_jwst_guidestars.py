"""Pilot C: JWST FGS guide-star light curves. Aggregate output only."""
import json, os
import numpy as np
from astropy.io import fits
from astroquery.mast import Mast, Observations

PIDS = [1366, 1534, 1803, 1345, 2732, 1324, 1181, 1210, 1727, 2738, 1433, 1837, 2079, 1963, 1180,
        2561, 3215, 4233, 1243, 1331, 2512, 3055, 4446, 5224, 6434]
res = {"programs": {}, "lightcurves": []}
public_fg = []
for pid in PIDS:
    try:
        t = Mast.mast_query("Mast.Jwst.Filtered.GuideStar", program=pid, columns="fileName,fileSize,isRestricted,publicReleaseDate")
        restr = np.array([str(x).lower() in ("true", "1") for x in t["isRestricted"]])
        res["programs"][pid] = {"files": len(t), "restricted": int(restr.sum())}
        for i in range(len(t)):
            fn = str(t["fileName"][i])
            if not restr[i] and "_gs-fg_" in fn and fn.endswith("_cal.fits"):
                public_fg.append((pid, fn, float(t["fileSize"][i] or 0)))
    except Exception as e:
        res["programs"][pid] = "FAILED " + repr(e)[:150]
ok = [v for v in res["programs"].values() if isinstance(v, dict)]
res["restricted_share"] = float(sum(v["restricted"] for v in ok) / max(1, sum(v["files"] for v in ok)))
print("programs:", json.dumps(res["programs"]), flush=True)
print("public GS-FG cal files:", len(public_fg), flush=True)

rng = np.random.default_rng(3)
# pick up to 8 files from different programs, total cap 2 GB
seen, chosen, tot = set(), [], 0.0
for pid, fn, sz in sorted(public_fg, key=lambda x: rng.random()):
    if pid in seen or sz > 5e8 or tot + sz > 2e9:
        continue
    chosen.append((pid, fn)); seen.add(pid); tot += sz
    if len(chosen) == 8:
        break

def lightcurve(path):
    with fits.open(path) as h:
        cube = next((x.data for x in h if x.data is not None and np.ndim(x.data) == 3), None)
        hdr = h[0].header
        if cube is None:
            cube = next((x.data for x in h if x.data is not None and np.ndim(x.data) == 4), None)
            cube = cube.reshape(-1, *cube.shape[-2:]) if cube is not None else None
        if cube is None:
            return None, None
        cube = np.asarray(cube, float)
        flux = np.nansum(cube, axis=(1, 2))
        t0, t1 = hdr.get("EXPSTART"), hdr.get("EXPEND")
        dur = (t1 - t0) * 86400 if t0 and t1 else len(flux) * 0.064
        t = np.linspace(0, dur, len(flux))
        return t, flux

for pid, fn in chosen:
    try:
        path = Observations.download_file(f"mast:JWST/product/{fn}", local_path=f"/tmp/{fn}")
        t, f = lightcurve(f"/tmp/{fn}")
        os.remove(f"/tmp/{fn}")
        if t is None or len(f) < 100:
            continue
        good = np.isfinite(f) & (f > 0)
        t, f = t[good], f[good] / np.median(f[good])
        hours = t[-1] / 3600
        # 1-minute bins, linear detrend
        nb = int(t[-1] // 60)
        if nb < 30:
            res["lightcurves"].append({"program": pid, "hours": hours, "note": "too short"}); continue
        b = np.minimum((t // 60).astype(int), nb - 1)
        lc = np.bincount(b, f, nb) / np.maximum(np.bincount(b, minlength=nb), 1)
        x = np.arange(nb); lc = lc / np.polyval(np.polyfit(x, lc, 1), x)
        ten = lc[: nb // 10 * 10].reshape(-1, 10).mean(1)
        prec = float(np.std(ten) * 1e6)
        rec = None
        if hours > 3:
            hits = 0
            for _ in range(20):
                c = rng.integers(60, nb - 60); inj = lc.copy(); inj[c - 30:c + 30] -= 0.01
                box = np.convolve(inj, np.ones(60) / 60, mode="valid")
                noise = np.std(np.convolve(lc, np.ones(60) / 60, mode="valid"))
                j = int(np.argmin(box)); snr = (1 - box[j]) / noise if noise > 0 else 0
                hits += (abs((j + 30) - c) <= 30) and snr >= 7
            rec = hits / 20
        res["lightcurves"].append({"program": pid, "hours": round(hours, 2), "prec_10min_ppm": round(prec), "inj_recovery": rec})
        print(res["lightcurves"][-1], flush=True)
    except Exception as e:
        print(pid, "FAILED", repr(e)[:200], flush=True)

precs = [l["prec_10min_ppm"] for l in res["lightcurves"] if "prec_10min_ppm" in l]
recs = [l["inj_recovery"] for l in res["lightcurves"] if l.get("inj_recovery") is not None]
res["median_prec_10min_ppm"] = float(np.median(precs)) if precs else None
res["mean_inj_recovery_gt3h"] = float(np.mean(recs)) if recs else None
res["PASS"] = bool(precs and recs and np.median(precs) <= 1000 and np.mean(recs) >= 0.8)
print("RESULT_C", json.dumps(res, default=float, indent=1))
