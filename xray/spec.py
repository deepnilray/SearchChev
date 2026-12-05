"""Emission-line measurement on optical spectra (rest-frame, z ~ 0) and public-spectrum lookups (DESI DR1, SDSS DR19, LAMOST)."""
import io, os, sys, time
import numpy as np, pandas as pd, requests
LINES = {"Halpha": (6562.8, (6540, 6590), [(6450, 6520), (6610, 6680)]), "Hbeta": (4861.3, (4845, 4880), [(4780, 4830), (4900, 4950)]),
         "HeII4686": (4685.7, (4675, 4698), [(4630, 4665), (4710, 4750)]), "Hgamma": (4340.5, (4328, 4352), [(4280, 4320), (4365, 4410)])}


def measure(wave, flux, ivar):
    """Equivalent widths (negative = emission) and S/N for the Balmer and He II lines. flux in any linear unit."""
    w, f, iv = map(np.asarray, (wave, flux, ivar)); res = {}
    for name, (l0, (a, b), sides) in LINES.items():
        sb = np.zeros(len(w), bool)
        for lo, hi in sides: sb |= (w > lo) & (w < hi)
        li = (w > a) & (w < b)
        if sb.sum() < 8 or li.sum() < 3: res[name] = (np.nan, np.nan); continue
        cont = np.nanmedian(f[sb]); 
        if not np.isfinite(cont) or cont <= 0: res[name] = (np.nan, np.nan); continue
        dw = np.gradient(w)[li]; ew = -np.sum((f[li] / cont - 1) * dw)       # EW > 0 absorption, convention: emission negative here via sign flip
        err = np.sqrt(np.sum((dw / cont) ** 2 / np.where(iv[li] > 0, iv[li], np.nan)))
        res[name] = (float(ew), float(abs(ew) / err) if np.isfinite(err) and err > 0 else np.nan)
    return res


def emission_verdict(res):
    """Compact-binary-like emission: Halpha or Hbeta emission (EW < -3 A at >5 sigma) and/or He II 4686 emission (EW < -1 A, >3 sigma)."""
    bal = any(res.get(k, (np.nan, np.nan))[0] < -3 and res[k][1] > 5 for k in ("Halpha", "Hbeta", "Hgamma"))
    he = res.get("HeII4686", (np.nan, np.nan))[0] < -1 and res["HeII4686"][1] > 3
    return ("Balmer" if bal else "") + ("+HeII" if he else "") if (bal or he) else ""


def tap(url, q, fmt="csv"):
    for k in range(4):
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=q), timeout=300)
            if r.ok and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
        except Exception: pass
        time.sleep(10 * (k + 1))
    return None


def desi(ra, dec):
    """Nearest DESI DR1 spectrum within 2" (NOIRLab Data Lab zpix) and its emission lines measured from the public healpix coadd."""
    d = 2 / 3600; cd = np.cos(np.radians(dec))
    q = (f"SELECT TOP 3 targetid, survey, program, healpix, z, spectype, subtype, mean_fiber_ra, mean_fiber_dec FROM desi_dr1.zpix "
         f"WHERE mean_fiber_ra BETWEEN {ra - d / cd} AND {ra + d / cd} AND mean_fiber_dec BETWEEN {dec - d} AND {dec + d}")
    x = tap("https://datalab.noirlab.edu/tap/sync", q)
    if x is None: return dict(desi_status="service_failed")
    if not len(x): return dict(desi_status="none")
    r = x.iloc[0]; out = dict(desi_status="found", desi_targetid=int(r.targetid), desi_spectype=r.spectype, desi_z=float(r.z), desi_subtype=str(r.subtype))
    try:
        from astropy.io import fits
        hp = int(r.healpix); url = (f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{r.survey}/{r.program}/{hp // 100}/{hp}/"
                                    f"coadd-{r.survey}-{r.program}-{hp}.fits")
        h = fits.open(url, use_fsspec=True, fsspec_kwargs=dict(block_size=2 ** 20))
        i = int(np.where(h["FIBERMAP"].data["TARGETID"] == r.targetid)[0][0])
        W, F, IV = [], [], []
        for arm in "BRZ":
            W.append(h[f"{arm}_WAVELENGTH"].data); F.append(h[f"{arm}_FLUX"].section[i]); IV.append(h[f"{arm}_IVAR"].section[i])
        res = measure(np.concatenate(W) / (1 + float(r.z) if abs(r.z) < 0.01 else 1), np.concatenate(F), np.concatenate(IV))
        out.update({f"desi_ew_{k}": v[0] for k, v in res.items()}); out.update({f"desi_sn_{k}": v[1] for k, v in res.items()})
        out["desi_emission"] = emission_verdict(res)
    except Exception as ex:
        out["desi_status"] = "found_spectrum_unreadable:" + str(ex)[:80]
    return out


def sdss(ra, dec):
    """SDSS DR19 SkyServer: specObj class/subclass within 2\"."""
    d = 2 / 3600; q = (f"select top 3 s.plate,s.mjd,s.fiberid,s.class,s.subclass,s.z from SpecObjAll s where s.ra between {ra - d / np.cos(np.radians(dec))} and "
                       f"{ra + d / np.cos(np.radians(dec))} and s.dec between {dec - d} and {dec + d} and s.sciencePrimary=1")
    for k in range(3):
        try:
            r = requests.get("https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch", params=dict(cmd=q, format="csv"), timeout=120)
            if r.ok and "#Table1" in r.text:
                x = pd.read_csv(io.StringIO(r.text), comment="#")
                if not len(x): return dict(sdss_status="none")
                a = x.iloc[0]; return dict(sdss_status="found", sdss_class=a["class"], sdss_subclass=a.subclass, sdss_z=a.z, sdss_plate_mjd_fiber=f"{a.plate}-{a.mjd}-{a.fiberid}")
        except Exception: pass
        time.sleep(5)
    return dict(sdss_status="service_failed")


def lamost(ra, dec):
    """LAMOST DR10 public low-resolution catalogue via VizieR where mirrored; spectra themselves need a login, so only class/subclass."""
    return dict(lamost_status="not_queried_login_required")
