"""Pilot B: variability in XMM-OM SUSS repeat detections (HEASARC xmmomsuss). Aggregate output only."""
import io, json, re, urllib.parse, urllib.request
import numpy as np
from astropy.io.votable import parse_single_table
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy import stats

TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"

def q(adql, maxrec=400000):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable",
                                   "MAXREC": str(maxrec), "QUERY": adql}).encode()
    with urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={"User-Agent": "pilot/1.0"}), timeout=600) as r:
        raw = r.read()
    try:
        return parse_single_table(io.BytesIO(raw)).to_table()
    except Exception:
        raise RuntimeError(raw[:600].decode("utf-8", "replace"))

cols = [str(c) for c in q("SELECT column_name FROM tap_schema.columns WHERE table_name LIKE '%xmmomsuss'")["column_name"]]
filters = sorted({m.group(1) for c in cols for m in [re.match(r"^([a-z0-9]+)_flux$", c)] if m and f"{m.group(1)}_flux_error" in cols})
print("filters:", filters, flush=True)
boxes = {"Lockman": (161.25, 57.7), "CDFS": (53.1, -27.8), "COSMOS": (150.1, 2.2), "XMMLSS": (35.5, -4.8), "Orion": (83.8, -5.4)}
fsel = ", ".join(f"{f}_flux, {f}_flux_error" for f in filters)
parts = []
for name, (ra, dec) in boxes.items():
    try:
        t = q(f"SELECT name, obsid, ra, dec, n_obsid, {fsel} FROM xmmomsuss WHERE n_obsid >= 3 AND "
              f"ra BETWEEN {ra-2.5} AND {ra+2.5} AND dec BETWEEN {dec-2.5} AND {dec+2.5}")
        print(name, "detections", len(t), "TRUNCATED" if len(t) >= 400000 else "", flush=True)
        parts.append(t)
    except Exception as e:
        print(name, "FAILED", repr(e)[:300], flush=True)
from astropy.table import vstack
t = vstack(parts)
names = np.array([str(x) for x in t["name"]])

def col(c):
    return np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan)
rng = np.random.default_rng(7)

codes, inv = np.unique(names, return_inverse=True)

def stats_by_source(flux, err, floor):
    """Arrays over source codes: chi2, dof, median S/N, weighted mean; and the valid mask k."""
    k = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    g = inv[k]; f = flux[k]; e0 = err[k]
    e = np.hypot(e0, floor * np.abs(f)); w = 1 / e**2
    n = np.bincount(g, minlength=len(codes))
    sw = np.bincount(g, w, minlength=len(codes)); swf = np.bincount(g, w * f, minlength=len(codes))
    mean = swf / np.where(sw > 0, sw, 1)
    chi = np.bincount(g, ((f - mean[g]) / e) ** 2, minlength=len(codes))
    snr = np.zeros(len(codes))
    order = np.argsort(g, kind="stable"); gs = g[order]; r = (f / e0)[order]
    starts = np.searchsorted(gs, np.arange(len(codes))); ends = np.searchsorted(gs, np.arange(len(codes)), side="right")
    for i in np.where(n >= 3)[0]:
        snr[i] = np.median(r[starts[i]:ends[i]])
    return chi, n - 1, snr, mean, n >= 3

res = {"n_detections": int(len(t)), "n_sources": int(len(codes)), "filters": {}}
grp = np.split(np.argsort(inv, kind="stable"), np.cumsum(np.bincount(inv, minlength=len(codes)))[:-1])
floors = {}
for f in filters:
    flux = col(f + "_flux"); err = col(f + "_flux_error")
    if np.isfinite(flux).sum() < 1000:
        continue
    for fl in np.arange(0, 0.3, 0.005):
        chi, dof, snr, mean, ok = stats_by_source(flux, err, fl)
        if ok.sum() == 0: break
        if np.median(stats.chi2.sf(chi[ok], dof[ok])) >= 0.5:
            floor = fl; calibrated = True; break
    else:
        floor = fl; calibrated = False
    floors[f] = floor
    chi, dof, snr, mean, ok = stats_by_source(flux, err, floor)
    p = stats.chi2.sf(chi[ok], dof[ok])
    # injection: 2% of sources with S/N>10 get a 0.3 mag change in one valid epoch
    elig = np.where(ok & (snr > 10))[0]
    inj = rng.choice(elig, size=max(1, int(0.02 * len(elig))), replace=False) if len(elig) else np.array([], int)
    flux_inj = flux.copy()
    for s_ in inj:
        idx = grp[s_][np.isfinite(flux[grp[s_]]) & (err[grp[s_]] > 0)]
        flux_inj[rng.choice(idx)] *= 10 ** (-0.4 * 0.3 * rng.choice([-1, 1]))
    ci, di, _, _, _ = stats_by_source(flux_inj, err, floor)
    rec = float((stats.chi2.sf(ci[inj], di[inj]) < 1e-3).mean()) if len(inj) else float("nan")
    # null control: per-source mean plus noise draws from the error model
    k = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    e = np.hypot(err[k], floor * np.abs(flux[k]))
    flux_null = flux.copy(); flux_null[k] = mean[inv[k]] + rng.normal(0, e)
    cn, dn, _, _, okn = stats_by_source(flux_null, err, floor)
    fp = float((stats.chi2.sf(cn[okn], dn[okn]) < 1e-3).mean())
    lowsnr = ok & (snr < 5)
    res["filters"][f] = {"sources": int(ok.sum()), "floor": float(floor), "calibrated": calibrated,
                         "flagged_frac_p1e-3": float((p < 1e-3).mean()),
                         "flagged_frac_lowSN": float((stats.chi2.sf(chi[lowsnr], dof[lowsnr]) < 1e-3).mean()) if lowsnr.any() else None,
                         "injection_recovery": rec, "n_injected": int(len(inj)), "null_false_flag": fp}
    print(f, res["filters"][f], flush=True)

# science check: Milliquas AGN vs rest (uvw1 or first filter with data)
try:
    mq = []
    for name, (ra, dec) in boxes.items():
        mq.append(q(f"SELECT ra, dec FROM milliquas WHERE ra BETWEEN {ra-2.5} AND {ra+2.5} AND dec BETWEEN {dec-2.5} AND {dec+2.5}"))
    mq = vstack(mq)
    first = np.zeros(len(codes), int); first[inv[::-1]] = np.arange(len(inv))[::-1]
    sra = np.array(t["ra"], float)[first]; sdec = np.array(t["dec"], float)[first]
    sc = SkyCoord(sra * u.deg, sdec * u.deg)
    mc = SkyCoord(np.array(mq["ra"], float) * u.deg, np.array(mq["dec"], float) * u.deg)
    _, d, _ = sc.match_to_catalog_sky(mc)
    agn = d.arcsec < 2
    best = max(res["filters"], key=lambda f: res["filters"][f]["sources"]) if res["filters"] else None
    if best:
        chi, dof, snr, mean, ok = stats_by_source(col(best + "_flux"), col(best + "_flux_error"), floors[best])
        flag = np.zeros(len(codes), bool); flag[ok] = stats.chi2.sf(chi[ok], dof[ok]) < 1e-3
        res["agn_check"] = {"filter": best, "n_agn": int((agn & ok).sum()),
                            "agn_flagged": float(flag[agn & ok].mean()) if (agn & ok).any() else None,
                            "other_flagged": float(flag[~agn & ok].mean())}
except Exception as e:
    res["agn_check"] = "FAILED " + repr(e)[:200]

ok = [v for v in res["filters"].values() if v["n_injected"] >= 5 and v["calibrated"]]
res["PASS"] = bool(ok) and all(v["injection_recovery"] >= 0.7 and v["null_false_flag"] < 0.005 for v in ok)
print("RESULT_B", json.dumps(res, default=float, indent=1))
