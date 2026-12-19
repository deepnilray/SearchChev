"""SearchChev channel 21: every independent check available on whether each archival Gaia DR4 transient is a supernova.

usage: python archsn/sncheck.py OUTDIR [--only] [NAME ...]        (default: the 11 targets plus AT 2017kjl)

Inputs (all in archsn/): specz_targets.csv (positions and dates, public on TNS), target_files.csv (DR4 epoch photometry
file), host_z.csv (spectroscopic host redshifts), atlas/*.txt (ATLAS forced photometry, matched to targets by position).

Checks; each gives one outcome per object: PASS / FAIL / INCONCLUSIVE / UNAVAILABLE (+ REVIEW, NOTE where stated).
  C1 archival spectra (LAMOST DR8-DR12 cone search, SDSS DR18 SpecObjAll) within 3.6"; a spectrum taken during the
     flare (MJD in [mjd_nondet, mjd_peak+150]) is downloaded and flagged REVIEW: a human must classify it.  Host spectra
     outside the flare give host redshifts (used by C3/C4) and classes (QSO -> C9).
  C2 Gaia DR4 epoch astrometry (DataLink): flux-weighted 2-D photocentre offset of the flare transits against the quiet
     transits, scan-angle aware, with a permutation null from the quiet transits and leave-one-out stability.
  C3 multi-survey light-curve fit (Gaia G/BP/RP host-subtracted + ATLAS c/o difference fluxes): SALT3 vs Nugent and
     all Vincenzi+19 core-collapse templates (sncosmo).
  C4 host redshift (host_z.csv, C1 host spectra, all VizieR redshift columns within 3") and peak absolute magnitude.
  C5 radio (VLASS epoch 1 QL, FIRST, NVSS within 5"): NOTE only.
  C6 X-ray/UV: skipped by design.
  C7 quiescence outside the flare (Gaia G and ATLAS baselines): repeated flaring argues for AGN / variable star.
  C8 colour evolution (Gaia BP-RP of the transient light): SNe redden after peak.
  C9 host AGN indicators (AllWISE W1-W2 >= 0.8, Milliquas, LAMOST/SDSS QSO class).
  C10 transient offset from the host nucleus (PS1 DR2 extended object vs Gaia mean + C2 shift), arcsec and kpc.
  C11 Pan-STARRS DR2 detections in the flare window (added to the C3 fit).
  C12 ASAS-SN Sky Patrol v2 light curve (pyasassn, optional) when the Gaia peak G < 18.
  C13 NEOWISE-R mid-IR echo 0.5-3 yr after peak (a strong long echo favours a nuclear flare).
  C14 X-ray (eRASS1 main, ROSAT 2RXS) within 15": AGN flag.
  C15 6dFGS / 2dFGRS spectra (fed into C1 and C4).
  Verdict: "strong photometric SN" / "SN-consistent, insufficient data" / "evidence against a normal SN" (see SUMMARY.md).
A failed lookup is UNAVAILABLE, never a negative result.
"""
import os, sys, io, re, json, time, glob, zipfile, traceback, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

NAMES = ["AT 2017kjm", "AT 2015gi", "AT 2016jmf", "AT 2016jmh", "AT 2017kje", "AT 2017kjg", "AT 2015go", "AT 2015gq",
         "AT 2016jme", "AT 2015gs", "AT 2015ha", "AT 2017kjl"]
ZP = {"g": 25.6874, "bp": 25.3385, "rp": 24.7479}           # Gaia DR3 Vega zero points (e-/s), as in lcfit.py
GBAND = {"g": "gaia::g", "bp": "gaia::gbp", "rp": "gaia::grp"}
ABAND = {"c": "atlasc", "o": "atlaso"}
UA = {"User-Agent": "searchchev-sncheck/1.0 (python-requests)"}
OUT = None
LOGF = None


def log(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(map(str, a))
    print(s, flush=True)
    if LOGF: LOGF.write(s + "\n"); LOGF.flush()


class Unavailable(Exception):
    pass


def http(url, params=None, timeout=120, tries=3, binary=False):
    import requests
    last = None
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout, headers=UA)
            if r.status_code >= 400: raise RuntimeError(f"HTTP {r.status_code}: {r.text[:150]!r}")
            return r.content if binary else r.text
        except Exception as e:
            last = e; log("   retry", k + 1, url[:90], type(e).__name__, str(e)[:150]); time.sleep(5 * (k + 1))
    raise Unavailable(f"{url[:100]}: {type(last).__name__}: {str(last)[:200]}")


def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600


def res(check, outcome, note="", **kw):
    d = dict(check=check, outcome=outcome, note=note)
    for k, v in kw.items():
        if isinstance(v, (np.floating, np.integer)): v = v.item()
        if isinstance(v, float) and np.isfinite(v): v = round(v, 5)
        d[k] = v
    return d


# ------------------------------------------------------------------------------------------------ light curves
def gaia_lc(T):
    import lcfit
    fn = T.get("file") if isinstance(T.get("file"), str) else None
    fn = fn or lcfit.file_for(T["source_id"])
    if fn is None: raise Unavailable("no DR4 epoch photometry file")
    lc = lcfit.light_curve(T["source_id"], fn)
    tnd, tpk = T["mjd_nondet"], T["mjd_peak"]
    quiet = (lc.mjd < tnd - 30) | (lc.mjd > tpk + 400)
    host, hsc = {}, {}
    for b in ("g", "bp", "rp"):
        q = lc.flux[quiet & (lc.band == b)]
        host[b] = float(np.median(q)) if len(q) >= 5 else np.nan
        hsc[b] = float(1.4826 * np.median(np.abs(q - np.median(q)))) if len(q) >= 5 else np.nan
    lc = lc.copy()
    lc["quiet"] = quiet
    lc["dflux"] = lc.flux - lc.band.map(host)
    lc["derr"] = np.hypot(lc.err, lc.band.map(hsc).fillna(0))
    return lc, host, hsc


def atlas_files():
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, "atlas", "*.txt"))):
        try:
            d = pd.read_csv(f, sep=r"\s+")
            d.columns = [c.lstrip("#") for c in d.columns]
            if len(d): out.append((f, float(d.RA.iloc[0]), float(d.Dec.iloc[0])))
        except Exception as e:
            log("atlas unreadable", f, e)
    return out


def atlas_lc(T, files):
    """Nightly weighted ATLAS difference fluxes (uJy, AB zp 23.9), baseline-offset corrected; None if no file."""
    m = [f for f, ra, dec in files if sep_arcsec(ra, dec, T["ra"], T["dec"]) < 2.0]
    if not m: return None, "no ATLAS forced photometry file for this position"
    d = pd.read_csv(m[0], sep=r"\s+"); d.columns = [c.lstrip("#") for c in d.columns]
    d = d[(d.err == 0) & (d.duJy > 0) & (d.duJy < 1000) & (d["chi/N"] < 5) & d.F.isin(["c", "o"])].copy()
    if d.empty: return None, "ATLAS file has no good rows"
    d["night"] = np.floor(d.MJD + 0.5)
    rows = []
    for (n, F), x in d.groupby(["night", "F"]):
        w = 1 / x.duJy.values ** 2
        rows.append(dict(mjd=float(np.average(x.MJD, weights=w)), band=F, flux=float(np.average(x.uJy, weights=w)),
                         err=float(1 / np.sqrt(w.sum())), n=len(x)))
    g = pd.DataFrame(rows)
    tnd, tpk = T["mjd_nondet"], T["mjd_peak"]
    g["base"] = (g.mjd < tnd - 30) | (g.mjd > tpk + 400)
    notes = []
    for F in ("c", "o"):
        b = g[g.base & (g.band == F)]
        if len(b) >= 5:
            off = float(np.average(b.flux, weights=1 / b.err ** 2))
            chi = (b.flux - off) / b.err
            s = float(max(1.0, 1.4826 * np.median(np.abs(chi - np.median(chi)))))
            sel = g.band == F
            g.loc[sel, "flux"] -= off; g.loc[sel, "err"] *= s
            notes.append(f"{F}: baseline offset {off:.1f} uJy, error scale {s:.2f}")
    return g, "; ".join(notes)


# ------------------------------------------------------------------------------------------------ C1 spectra
LAMOST_REL = ["dr12/v1.0", "dr11/v2.0", "dr11/v1.0", "dr10/v2.0", "dr9/v2.0", "dr8/v2.0"]


def lamost(T, sdir):
    from astropy.io.votable import parse
    rows, errs, ok = [], [], 0
    for rel in LAMOST_REL:
        try:
            txt = http(f"https://www.lamost.org/{rel}/voservice/conesearch",
                       dict(ra=f"{T['ra']:.6f}", dec=f"{T['dec']:.6f}", sr="0.001"), timeout=90, tries=2)
            if "<VOTABLE" not in txt[:3000]: raise Unavailable("not a VOTable: " + txt[:120])
            if re.search(r'name="QUERY_STATUS"\s+value="ERROR"', txt): raise Unavailable("QUERY_STATUS ERROR")
            vo = parse(io.BytesIO(txt.encode()))
            tabs = [t for r in vo.resources for t in r.tables]
            ok += 1
            for t in tabs:
                tt = t.to_table(use_names_over_ids=True)
                for r in tt:
                    d = {re.sub(r"^catalogue_", "", c): (None if np.ma.is_masked(r[c]) else r[c]) for c in tt.colnames}
                    d = {k: (v.item() if hasattr(v, "item") else v) for k, v in d.items()}
                    d = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in d.items()}
                    d["release"] = rel; rows.append(d)
        except Exception as e:
            errs.append(f"{rel}: {str(e)[:120]}")
    if ok == 0: raise Unavailable("LAMOST: " + " | ".join(errs))
    out = []
    seen = set()
    for d in rows:
        oid = str(d.get("obsid"))
        if oid in seen: continue
        seen.add(oid)
        ra, dec = d.get("ra") or d.get("ra_obs"), d.get("dec") or d.get("dec_obs")
        try: mjd = float(d.get("mjd"))
        except Exception: mjd = np.nan
        out.append(dict(survey="LAMOST", id=oid, release=d["release"], mjd=mjd, lmjd=d.get("lmjd"),
                        obsdate=d.get("obsdate"), cls=d.get("class"), subclass=d.get("subclass"), z=d.get("z"),
                        snrg=d.get("snrg"), snrr=d.get("snrr"),
                        sep=float(sep_arcsec(T["ra"], T["dec"], float(ra), float(dec))) if ra is not None else np.nan,
                        url=f"https://www.lamost.org/{d['release']}/spectrum/fits/{oid}",
                        png=f"https://www.lamost.org/{d['release']}/spectrum/png/{oid}"))
    return out, errs


def sdss(T):
    r = 3.6 / 3600; cd = max(np.cos(np.radians(T["dec"])), 1e-3)
    q = (f"SELECT specobjid, ra, dec, mjd, plate, fiberid, run2d, class, subclass, z, zerr, zwarning, survey, programname "
         f"FROM SpecObjAll WHERE dec BETWEEN {T['dec'] - r:.7f} AND {T['dec'] + r:.7f} "
         f"AND ra BETWEEN {T['ra'] - r / cd:.7f} AND {T['ra'] + r / cd:.7f}")
    txt = http("https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch", dict(cmd=q, format="json"), timeout=120)
    try: j = json.loads(txt)
    except Exception: raise Unavailable("SDSS: non-JSON reply " + txt[:150])
    if not isinstance(j, list) or not j or "Rows" not in j[0]: raise Unavailable("SDSS: unexpected reply " + txt[:150])
    out = []
    for d in j[0]["Rows"]:
        s = float(sep_arcsec(T["ra"], T["dec"], d["ra"], d["dec"]))
        if s > 3.6: continue
        p, m, f, rd = int(d["plate"]), int(d["mjd"]), int(d["fiberid"]), str(d["run2d"]).strip()
        out.append(dict(survey="SDSS", id=str(d["specobjid"]), release="DR18", mjd=float(m), obsdate=None,
                        cls=d.get("class"), subclass=d.get("subclass"), z=d.get("z"), zwarning=d.get("zwarning"),
                        sep=s, program=d.get("programname"),
                        url=f"https://data.sdss.org/sas/dr18/spectro/sdss/redux/{rd}/spectra/lite/{p:04d}/spec-{p:04d}-{m}-{f:04d}.fits",
                        url2=f"https://dr18.sdss.org/optical/spectrum/view/data/format=fits/spec=lite?plateid={p}&mjd={m}&fiberid={f}"))
    return out


def c1_spectra(T, ctx):
    sdir = os.path.join(OUT, "spectra", T["tag"]); os.makedirs(sdir, exist_ok=True)
    allsp, unav = [], []
    for name, fn in (("LAMOST", lambda: lamost(T, sdir)), ("SDSS", lambda: (sdss(T), []))):
        try:
            sp, errs = fn(); allsp += sp
            if errs: log("   ", name, "partial:", errs)
        except Exception as e:
            unav.append(f"{name}: {str(e)[:200]}")
    allsp += [dict(s) for s in ctx.get("c15_spectra", [])]          # 6dFGS / 2dFGRS (C15)
    lo, hi = T["mjd_nondet"], T["mjd_peak"] + 150
    for s in allsp:
        s["in_window"] = bool(np.isfinite(s["mjd"]) and lo <= s["mjd"] <= hi)
        s["dt_peak"] = s["mjd"] - T["mjd_peak"] if np.isfinite(s["mjd"]) else np.nan
        if s["in_window"]:
            for key, ext in (("url", ".fits"), ("url2", ".fits"), ("png", ".png")):
                if not s.get(key) or (key == "url2" and s.get("saved_fits")): continue
                try:
                    b = http(s[key], timeout=120, tries=2, binary=True)
                    if len(b) < 500: raise Unavailable(f"tiny file {len(b)} B")
                    gz = ".gz" if b[:2] == b"\x1f\x8b" else ""
                    fn = os.path.join(sdir, f"{s['survey']}_{s['id']}{ext}{gz}")
                    open(fn, "wb").write(b); s["saved_" + ext[1:]] = os.path.relpath(fn, OUT)
                except Exception as e:
                    s["dl_err_" + key] = str(e)[:150]
    pd.DataFrame(allsp).to_csv(os.path.join(sdir, "spectra.csv"), index=False)
    ctx["spectra"] = allsp
    inw = [s for s in allsp if s["in_window"]]
    if unav and not allsp and len(unav) == 2:
        return res("C1", "UNAVAILABLE", " | ".join(unav))
    desc = "; ".join(f"{s['survey']} {s['id']} MJD {s['mjd']:.1f} (peak{s['dt_peak']:+.0f} d) class={s['cls']} z={s['z']} sep={s['sep']:.1f}\""
                     if np.isfinite(s["mjd"]) else
                     f"{s['survey']} {s['id']} ({s.get('epoch', 'date unknown')}) class={s['cls']} z={s['z']} sep={s['sep']:.1f}\""
                     for s in allsp)
    if inw:
        return res("C1", "REVIEW", "spectrum taken during the flare saved for human classification: " + desc
                   + (" | unavailable: " + " | ".join(unav) if unav else ""), n_spec=len(allsp), n_in_window=len(inw))
    note = ("no spectrum during the flare (not evidence against a SN)" + (": other spectra " + desc if allsp else "")
            + (" | unavailable: " + " | ".join(unav) if unav else ""))
    return res("C1", "INCONCLUSIVE", note,
               n_spec=len(allsp), n_in_window=0)


# ------------------------------------------------------------------------------------------------ C2 astrometry
DL = "https://gea.esac.esa.int/data-server/"
C2_FLOOR_MAS = 10.0      # shifts below this are within Gaia scan-angle-dependent centroid systematics for galaxies


def _arr(v):
    """cell -> 1-D float array (handles numpy/masked arrays, lists, and '[..]' '(..)' '{..}' strings)."""
    if v is None: return np.array([np.nan])
    if isinstance(v, (bytes,)): v = v.decode()
    if isinstance(v, str):
        s = v.strip().strip("[](){}")
        if s == "" or s.lower() in ("null", "none", "nan", "--"): return np.array([np.nan])
        out = []
        for p in re.split(r"[,\s]+", s):
            p = p.strip()
            if not p: continue
            if p.lower() == "true": out.append(1.0)
            elif p.lower() == "false": out.append(0.0)
            else:
                try: out.append(float(p))
                except ValueError: out.append(np.nan)
        return np.array(out, dtype=float)
    if np.ma.isMaskedArray(v): return np.ma.filled(v.astype(float), np.nan).ravel()
    a = np.asarray(v)
    if a.dtype == object:
        return np.array([np.nan if (x is None or (np.ma.is_masked(x))) else float(x) for x in a.ravel()])
    return a.astype(float).ravel()


def parse_epoch_astrometry(blob):
    """bytes (csv / ecsv / VOTable / FITS, possibly zipped) -> DataFrame, one row per transit."""
    from astropy.table import Table
    parts = []
    if blob[:2] == b"PK":
        z = zipfile.ZipFile(io.BytesIO(blob))
        parts = [(n, z.read(n)) for n in z.namelist() if not n.endswith("/")]
    else:
        parts = [("data", blob)]
    frames = []
    for n, b in parts:
        head = b[:4000].lstrip()
        t = None
        try:
            if head.startswith(b"<?xml") or b"<VOTABLE" in head:
                from astropy.io.votable import parse
                vo = parse(io.BytesIO(b)); tabs = [x for r in vo.resources for x in r.tables]
                if tabs: t = tabs[0].to_table(use_names_over_ids=True)
            elif head.startswith(b"SIMPLE"):
                t = Table.read(io.BytesIO(b), format="fits")
            elif head.startswith(b"# %ECSV"):
                t = Table.read(b.decode(), format="ascii.ecsv")
            if t is not None:
                df = pd.DataFrame({c: list(t[c]) if t[c].ndim > 1 or t[c].dtype == object else np.asarray(t[c]) for c in t.colnames})
            else:
                txt = b.decode(errors="replace")
                lines = [l for l in txt.splitlines() if not l.startswith("#")]
                df = pd.read_csv(io.StringIO("\n".join(lines)), dtype=str, keep_default_na=False)
        except Exception as e:
            log("   astrometry part unparsable", n, type(e).__name__, str(e)[:120]); continue
        if len(df): frames.append(df)
    if not frames: raise Unavailable("epoch astrometry: no parsable table in reply (" + blob[:120].decode(errors="replace") + ")")
    return pd.concat(frames, ignore_index=True)


def per_ccd(df):
    """Explode a transit table into per-CCD rows with mjd, psi (deg), al (mas), eal (mas), used, transit."""
    cols = {c.lower(): c for c in df.columns}
    need = {"time": ["obs_time_tcb", "obs_time", "time"], "psi": ["scan_pos_angle", "scan_angle", "theta"],
            "al": ["centroid_pos_al", "al_position", "abscissa", "w"],
            "eal": ["centroid_pos_error_al", "centroid_pos_al_error", "al_error"]}
    pick = {}
    for k, cands in need.items():
        for c in cands:
            if c in cols: pick[k] = cols[c]; break
        if k not in pick: raise Unavailable(f"epoch astrometry: no column for {k}; columns: {list(df.columns)[:40]}")
    used = cols.get("used_by_agis_al"); tid = cols.get("transit_id"); pfa = cols.get("parallax_factor_al")
    rows = []
    for i, r in df.iterrows():
        t, p, a, e = (_arr(r[pick[k]]) for k in ("time", "psi", "al", "eal"))
        n = max(len(t), len(a))
        bc = lambda x: x if len(x) == n else (np.full(n, x[0]) if len(x) == 1 else np.full(n, np.nan))
        t, p, a, e = bc(t), bc(p), bc(a), bc(e)
        u = bc(_arr(r[used])) if used else np.full(n, 1.0)
        for k in range(n):
            rows.append(dict(transit=str(r[tid]) if tid else str(i), t=t[k], psi=p[k], al=a[k], eal=e[k], used=u[k],
                             pfa=float(_arr(r[pfa])[0]) if pfa else np.nan))
    c = pd.DataFrame(rows)
    tt = np.nanmedian(c.t)
    if tt > 1e12: c["mjd"] = 55197.0 + c.t / 86400e9          # ns since J2010.0 (TCB)
    elif tt > 2.4e6: c["mjd"] = c.t - 2400000.5               # JD
    elif tt > 4e4: c["mjd"] = c.t                              # MJD
    else: c["mjd"] = 55197.0 + c.t                             # days since J2010.0
    return c


def transits(c):
    """Per-transit weighted mean AL position (mas), its error, scan angle, time."""
    c = c[np.isfinite(c.al) & np.isfinite(c.eal) & (c.eal > 0) & (c.eal < 100) & np.isfinite(c.psi) & np.isfinite(c.mjd)]
    out = []
    for tr, x in c.groupby("transit"):
        y = x[x.used > 0.5] if (x.used > 0.5).sum() >= 2 else x
        if len(y) < 1: continue
        w = 1 / y.eal ** 2; m = float(np.sum(w * y.al) / w.sum()); ef = float(1 / np.sqrt(w.sum()))
        sc = float(np.std(y.al, ddof=1) / np.sqrt(len(y))) if len(y) >= 3 else 0.0
        # scan angle: mean on the circle (degrees)
        ps = np.radians(y.psi)
        out.append(dict(transit=tr, mjd=float(np.median(y.mjd)), psi=float(np.degrees(np.arctan2(np.sin(ps).mean(), np.cos(ps).mean()))),
                        al=m, eal=max(ef, sc), nccd=len(y)))
    return pd.DataFrame(out)


def fetch_epoch_astrometry(sid, adir):
    """Per-CCD epoch astrometry from the ESA DataLink.  Tries the access_url the link list gives for every astrometry
    RETRIEVAL_TYPE first, then the documented data?RETRIEVAL_TYPE=..&FORMAT=.. form."""
    from astropy.io.votable import parse
    urls, link_types, linklog = [], [], []
    try:
        txt = http(DL + "datalink/links", dict(ID=f"Gaia DR4 {sid}"), timeout=120, tries=2)
        open(os.path.join(adir, f"links_{sid}.xml"), "w").write(txt)
        t = parse(io.BytesIO(txt.encode())).get_first_table().to_table(use_names_over_ids=True)
        for r in t:
            u = str(r["access_url"]).strip()
            linklog.append(f"{u}\t{r['description'] if 'description' in t.colnames else ''}")
            m = re.search(r"RETRIEVAL_TYPE=([A-Za-z0-9_]+)", u)
            if m:
                link_types.append(m.group(1))
                if "ASTROMETRY" in m.group(1).upper() and "CROWD" not in m.group(1).upper(): urls.append((m.group(1), u, None))
    except Exception as e:
        linklog.append(f"links UNAVAILABLE: {type(e).__name__}: {str(e)[:200]}")
    open(os.path.join(adir, f"links_{sid}.txt"), "w").write("\n".join(linklog) + "\n")
    log("   datalink types:", link_types)
    types = [u[0] for u in urls] or ["EPOCH_ASTROMETRY"]
    for typ in types:
        for fmt in ("votable", "csv"):
            urls.append((typ, DL + "data", dict(RETRIEVAL_TYPE=typ, ID=str(sid), RELEASE="Gaia DR4",
                                                DATA_STRUCTURE="INDIVIDUAL", FORMAT=fmt)))
    errs = []
    for typ, u, params in urls:
        try:
            b = http(u, params, timeout=180, tries=2, binary=True)
            if len(b) < 50: raise Unavailable(f"empty reply ({len(b)} B)")
            c = per_ccd(parse_epoch_astrometry(b))
            ext = "zip" if b[:2] == b"PK" else ("xml" if b.lstrip()[:1] == b"<" else "csv")
            open(os.path.join(adir, f"epoch_astrometry_{sid}.{ext}"), "wb").write(b)
            return c, f"{typ} {'link' if params is None else params['FORMAT']}", link_types
        except Exception as e:
            errs.append(f"{typ}/{'link' if params is None else params['FORMAT']}: {str(e)[:120]}")
    raise Unavailable("epoch astrometry: " + " | ".join(errs[:4]) + f" (link types: {link_types})")


def offset_fit(tr, frac, sel_fit):
    """Weighted LSQ: al = dA sin(psi) + dD cos(psi) + a2 cos(2psi) + b2 sin(2psi) + frac*(sA sin psi + sD cos psi).
    Returns (params, cov, chi2, dof)."""
    p = np.radians(tr.psi.values[sel_fit]); f = frac[sel_fit]
    X = np.column_stack([np.sin(p), np.cos(p), np.cos(2 * p), np.sin(2 * p), f * np.sin(p), f * np.cos(p)])
    y = tr.al.values[sel_fit]; w = 1 / tr.eal.values[sel_fit] ** 2
    A = X.T @ (X * w[:, None]); bvec = X.T @ (w * y)
    cov = np.linalg.pinv(A); par = cov @ bvec
    r = y - X @ par; chi2 = float(np.sum(w * r ** 2)); dof = max(1, len(y) - 6)
    return par, cov, chi2, dof, r


def c2_astrometry(T, ctx):
    adir = os.path.join(OUT, "astrometry"); os.makedirs(adir, exist_ok=True)
    try:
        c, how, types = fetch_epoch_astrometry(T["source_id"], adir)
    except Unavailable as e:
        return res("C2", "UNAVAILABLE", str(e)[:400])
    tr = transits(c)
    if len(tr) < 8: return res("C2", "INCONCLUSIVE", f"only {len(tr)} usable transits ({how})", n_transits=len(tr))
    lc = ctx.get("lc")
    frac = np.zeros(len(tr)); matched = np.zeros(len(tr), bool)
    if lc is not None:
        g = lc[lc.band == "g"].sort_values("mjd")
        for i, t in enumerate(tr.mjd.values):
            j = np.argmin(np.abs(g.mjd.values - t)) if len(g) else -1
            if j >= 0 and abs(g.mjd.values[j] - t) < 0.1 and g.flux.values[j] > 0:
                frac[i] = np.clip(g.dflux.values[j] / g.flux.values[j], 0, 1); matched[i] = True
    else:
        return res("C2", "UNAVAILABLE", "no Gaia light curve to weight the flare transits")
    flare = (frac >= 0.1) & (tr.mjd.values >= T["mjd_nondet"] - 5) & (tr.mjd.values <= T["mjd_peak"] + 250)
    frac = np.where(flare, frac, 0.0)
    quietm = (tr.mjd.values < T["mjd_nondet"] - 30) | (tr.mjd.values > T["mjd_peak"] + 400)
    fitm = flare | quietm
    nfl = int(flare.sum())
    tr.assign(frac=frac, flare=flare, quiet=quietm).to_csv(os.path.join(adir, f"transits_{T['tag']}.csv"), index=False)
    base = dict(n_transits=len(tr), n_flare=nfl, n_quiet=int(quietm.sum()), retrieval=how,
                t_first=float(tr.mjd.min()), t_last=float(tr.mjd.max()))
    if nfl < 2: return res("C2", "INCONCLUSIVE", f"{nfl} flare transits with SN light fraction >= 0.1 in epoch astrometry", **base)
    if quietm.sum() < 6: return res("C2", "INCONCLUSIVE", "fewer than 6 quiet transits", **base)
    # robust clip of quiet outliers, then error scaling from the quiet transits
    for _ in range(3):
        par, cov, chi2, dof, r = offset_fit(tr, frac, fitm)
        z = r / tr.eal.values[fitm]; mad = 1.4826 * np.median(np.abs(z - np.median(z)))
        bad = np.zeros(len(tr), bool); idx = np.where(fitm)[0]
        bad[idx[(np.abs(z) > 5 * max(mad, 1)) & ~flare[idx]]] = True
        if not bad.any(): break
        fitm &= ~bad
    par, cov, chi2, dof, r = offset_fit(tr, frac, fitm)
    s2 = max(1.0, chi2 / dof); cov = cov * s2
    sA, sD = par[4], par[5]; C = cov[4:6, 4:6]
    sep = float(np.hypot(sA, sD))
    try: zsig = float(np.sqrt(np.array([sA, sD]) @ np.linalg.solve(C, np.array([sA, sD]))))
    except np.linalg.LinAlgError: zsig = np.nan
    ev = np.linalg.eigvalsh(C); smaj, smin = float(np.sqrt(max(ev[-1], 0))), float(np.sqrt(max(ev[0], 0)))
    psi_fl = np.radians(tr.psi.values[flare]) % np.pi
    dpsi = 0.0
    for a in psi_fl:
        for b in psi_fl:
            d = abs(a - b); dpsi = max(dpsi, np.degrees(min(d, np.pi - d)))
    # permutation null: give the flare fractions to random sets of quiet transits
    rng = np.random.default_rng(int(T["source_id"]) % 2 ** 32)
    qi = np.where(fitm & quietm)[0]; fv = frac[flare]; null = []
    if len(qi) >= nfl + 6:
        for _ in range(500):
            pick = rng.choice(qi, size=nfl, replace=False)
            ff = np.zeros(len(tr)); ff[pick] = rng.permutation(fv)
            m = fitm & quietm
            pp, cc, ch, dd, _ = offset_fit(tr, ff, m)
            cc = cc * max(1.0, ch / dd)
            try: null.append(float(np.sqrt(pp[4:6] @ np.linalg.solve(cc[4:6, 4:6], pp[4:6]))))
            except np.linalg.LinAlgError: pass
    p_perm = float((np.sum(np.array(null) >= zsig) + 1) / (len(null) + 1)) if null and np.isfinite(zsig) else np.nan
    # leave-one-out over flare transits
    loo = []
    for i in np.where(flare)[0]:
        ff = frac.copy(); ff[i] = 0; m = fitm.copy(); m[i] = False
        if (ff > 0).sum() < 1: continue
        pp, cc, ch, dd, _ = offset_fit(tr, ff, m); cc = cc * max(1.0, ch / dd)
        try: loo.append(float(np.sqrt(pp[4:6] @ np.linalg.solve(cc[4:6, 4:6], pp[4:6]))))
        except np.linalg.LinAlgError: pass
    loo_min = float(min(loo)) if loo else np.nan
    pa = float(np.degrees(np.arctan2(sA, sD)) % 360)
    m = dict(base, sep_mas=sep, pa_deg=pa, sA_mas=float(sA), sD_mas=float(sD), sig_major_mas=smaj, sig_minor_mas=smin,
             z_offset=zsig, p_perm=p_perm, loo_min_z=loo_min, flare_psi_span_deg=float(dpsi), err_scale=float(np.sqrt(s2)))
    _plot_astrometry(tr, frac, flare, quietm, par, T)
    # for C10: full parameter vector and covariance, and the weighted mean light fraction over the fitted transits
    wfit = 1 / tr.eal.values[fitm] ** 2
    ctx["c2"] = dict(par=np.array(par, float), cov=np.array(cov, float), how=how,
                     fbar=float(np.sum(wfit * frac[fitm]) / wfit.sum()), med_al=float(np.median(np.abs(tr.al.values))))
    two_d = dpsi >= 30 and smaj < 10 * max(smin, 1e-9)
    if sep < C2_FLOOR_MAS:
        return res("C2", "INCONCLUSIVE", f"shift {sep:.1f}+-{smaj:.1f} mas ({zsig:.1f} sigma) is below the {C2_FLOOR_MAS:.0f} mas "
                   "scan-angle systematics floor: neither off-nuclear nor nuclear is claimed", **m)
    if two_d and np.isfinite(zsig) and zsig > 3 and (np.isnan(p_perm) or p_perm < 0.01) and (np.isnan(loo_min) or loo_min > 2):
        return res("C2", "PASS", f"off-nuclear photocentre shift {sep:.0f} mas at PA {pa:.0f} deg ({zsig:.1f} sigma, permutation p={p_perm:.3g})", **m)
    if two_d and sep + 2 * smaj < 100:
        return res("C2", "FAIL", f"offset constrained below 100 mas (|s|={sep:.0f}+2x{smaj:.0f} mas): nuclear", **m)
    why = ("flare transits span only %.0f deg of scan angle (1-D constraint)" % dpsi) if not two_d else \
          f"offset {sep:.0f}+-{smaj:.0f} mas, {zsig:.1f} sigma, p_perm={p_perm:.3g}, LOO min {loo_min:.1f} sigma"
    return res("C2", "INCONCLUSIVE", why, **m)


def _plot_astrometry(tr, frac, flare, quiet, par, T):
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        p = np.radians(tr.psi.values)
        model0 = par[0] * np.sin(p) + par[1] * np.cos(p) + par[2] * np.cos(2 * p) + par[3] * np.sin(2 * p)
        resid = tr.al.values - model0
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        for a, x in ((ax[0], tr.mjd.values), (ax[1], tr.psi.values)):
            a.errorbar(x[quiet], resid[quiet], tr.eal.values[quiet], fmt=".", c="0.5", label="quiet")
            a.errorbar(x[flare], resid[flare], tr.eal.values[flare], fmt="o", c="r", label="flare")
            a.set_ylabel("AL residual (mas)")
        pred = frac * (par[4] * np.sin(p) + par[5] * np.cos(p))
        ax[0].plot(tr.mjd.values[flare], pred[flare], "kx", label="offset model"); ax[0].set_xlabel("MJD"); ax[0].legend()
        ax[1].set_xlabel("scan angle (deg)"); fig.suptitle(T["tns_name"])
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "astrometry", f"{T['tag']}.png"), dpi=90); plt.close(fig)
    except Exception as e:
        log("   astrometry plot failed", e)


# ------------------------------------------------------------------------------------------------ C3 light-curve fit
_v19 = None


def cc_models():
    global _v19
    if _v19 is None:
        import sncosmo
        from sncosmo.registry import _get_registry
        reg = _get_registry(sncosmo.Source)
        _v19 = sorted({k[0] for k in reg._loaders if k[0].startswith("v19-") and not k[0].endswith("-corr")})
    return ["nugent-sn1bc", "nugent-sn2p", "nugent-sn2l", "nugent-sn2n"] + _v19


def fit_table(T, ctx):
    from astropy.table import Table
    lc, alc = ctx.get("lc"), ctx.get("atlas")
    lo, hi = T["mjd_nondet"] - 30, T["mjd_peak"] + 100
    parts = []
    if lc is not None:
        w = lc[(lc.mjd >= lo) & (lc.mjd <= hi)]
        w = w[np.isfinite(w.dflux) & np.isfinite(w.derr)]
        parts.append(pd.DataFrame(dict(time=w.mjd, band=w.band.map(GBAND), flux=w.dflux, fluxerr=w.derr,
                                       zp=w.band.map(ZP), zpsys="vega", src="gaia")))
    if alc is not None:
        w = alc[(alc.mjd >= lo) & (alc.mjd <= hi)]
        parts.append(pd.DataFrame(dict(time=w.mjd, band=w.band.map(ABAND), flux=w.flux, fluxerr=w.err, zp=23.9,
                                       zpsys="ab", src="atlas")))
    p1 = ctx.get("ps1")
    if p1 is not None and len(p1):
        w = p1[(p1.mjd >= lo) & (p1.mjd <= hi)]
        parts.append(pd.DataFrame(dict(time=w.mjd, band=w.band.map(lambda b: f"ps1::{b}"), flux=w.dflux, fluxerr=w.derr,
                                       zp=23.9, zpsys="ab", src="ps1")))
    d = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if len(d): d = d[np.isfinite(d.flux) & (d.fluxerr > 0)].reset_index(drop=True)
    return d, Table.from_pandas(d.drop(columns="src")) if len(d) else None


def fit_one(name, data, tpk, zfix, zlo=0.01, zhi=0.4):
    import sncosmo
    model = sncosmo.Model(source=name)
    nug = name.startswith("nugent")
    pars = ["t0", "x0", "x1", "c"] if name == "salt3" else ["t0", "amplitude"]
    bounds = {"t0": (tpk - 80, tpk + 20) if nug else (tpk - 50, tpk + 40)}
    starts = (-45, -25, -5) if nug else ((-15, 0, 15) if name == "salt3" else (-15, 5))
    if name == "salt3": bounds.update(x1=(-5, 5), c=(-0.5, 1.0))
    if zfix is not None: model.set(z=zfix)
    else: pars = ["z"] + pars; bounds["z"] = (zlo, zhi); model.set(z=min(max(0.08, zlo), zhi))
    best = None
    for dt in starts:
        model.set(t0=tpk + dt)
        try:
            r, fm = sncosmo.fit_lc(data, model, pars, bounds=bounds, modelcov=False, guess_t0=False, guess_z=False)
            if best is None or r.chisq < best[0].chisq: best = (r, fm)
        except Exception:
            continue
    if best is None: return None
    r, fm = best
    out = dict(model=name, chi2=float(r.chisq), ndof=int(r.ndof), t0=float(fm.get("t0")), z=float(fm.get("z")))
    if name == "salt3": out.update(x1=float(fm.get("x1")), c=float(fm.get("c")), x0=float(fm.get("x0")))
    return out, fm


def c3_lcfit(T, ctx):
    d, data = fit_table(T, ctx)
    if data is None or len(d) < 6: return res("C3", "INCONCLUSIVE", f"only {len(d)} light-curve points in the window")
    snr = d.flux / d.fluxerr
    if (snr > 5).sum() < 3: return res("C3", "INCONCLUSIVE", f"only {(snr > 5).sum()} points at S/N>5 in the window")
    d.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_fitdata.csv"), index=False)
    zfix = ctx.get("z_spec")
    rows, fms = [], {}
    for name in ["salt3"] + cc_models():
        try:
            got = fit_one(name, data, T["mjd_peak"], zfix)
            if got is None: rows.append(dict(model=name, note="fit failed")); continue
            rows.append(got[0]); fms[name] = got[1]
        except Exception as e:
            rows.append(dict(model=name, note=f"{type(e).__name__}: {str(e)[:100]}"))
    R = pd.DataFrame(rows)
    ok = R[R.get("chi2", pd.Series(dtype=float)).notna()] if "chi2" in R else R.iloc[0:0]
    if ok.empty or "salt3" not in set(ok.model):
        R.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_fits.csv"), index=False)
        return res("C3", "INCONCLUSIVE", "SALT3 or all CC fits failed", n_points=len(d))
    b = ok.loc[ok.chi2.idxmin()]; s2 = max(1.0, b.chi2 / max(b.ndof, 1))
    R["chi2_scaled"] = R.get("chi2") / s2
    R.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_fits.csv"), index=False)
    ok = R[R.chi2_scaled.notna()]
    ia = ok[ok.model == "salt3"].iloc[0]; cc = ok[ok.model != "salt3"]
    if cc.empty: return res("C3", "INCONCLUSIVE", "all core-collapse fits failed", n_points=len(d))
    bcc = cc.loc[cc.chi2_scaled.idxmin()]
    dchi = float(bcc.chi2_scaled - ia.chi2_scaled)     # > 0 favours Ia
    redchi = float(b.chi2 / max(b.ndof, 1))
    m = dict(n_points=len(d), n_gaia=int((d.src == "gaia").sum()), n_atlas=int((d.src == "atlas").sum()),
             n_ps1=int((d.src == "ps1").sum()),
             z_fixed=zfix if zfix is not None else "", salt3_chi2=float(ia.chi2), salt3_ndof=int(ia.ndof),
             salt3_x1=float(ia.x1), salt3_c=float(ia.c), salt3_z=float(ia.z), salt3_t0=float(ia.t0),
             best_cc=bcc.model, best_cc_chi2=float(bcc.chi2), best_cc_z=float(bcc.z), best_redchi2=redchi,
             err_scale2=float(s2), dchi2_cc_minus_ia=dchi)
    _plot_lc(T, d, fms, ["salt3", bcc.model])
    if redchi > 10: return res("C3", "INCONCLUSIVE", f"no SN template fits (best reduced chi2 {redchi:.1f}, {b.model})", **m)
    if dchi >= 10 and -3 <= ia.x1 <= 3 and -0.3 <= ia.c <= 0.3:
        return res("C3", "PASS", f"Ia: SALT3 x1={ia.x1:.2f} c={ia.c:.2f} z={ia.z:.3f}, Delta chi2={dchi:.1f} over {bcc.model}", sn_type="Ia", **m)
    if dchi <= -10:
        return res("C3", "PASS", f"CC: {bcc.model} z={bcc.z:.3f}, Delta chi2={-dchi:.1f} over SALT3", sn_type="CC", **m)
    return res("C3", "INCONCLUSIVE", f"Ia vs CC Delta chi2={dchi:.1f} (SALT3 x1={ia.x1:.2f} c={ia.c:.2f}); best {b.model}", **m)


def _plot_lc(T, d, fms, names):
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 5))
        tt = np.linspace(d.time.min() - 5, d.time.max() + 5, 300)
        cols = {"gaia::g": "g", "gaia::gbp": "b", "gaia::grp": "r", "atlasc": "c", "atlaso": "orange",
                "ps1::g": "darkgreen", "ps1::r": "darkred", "ps1::i": "purple", "ps1::z": "brown", "ps1::y": "k"}
        for bnd, x in d.groupby("band"):
            mag0 = x.zp.iloc[0]
            ax.errorbar(x.time, x.flux * 10 ** (-0.4 * (mag0 - 25)), x.fluxerr * 10 ** (-0.4 * (mag0 - 25)), fmt="o",
                        c=cols.get(bnd, "k"), ms=3, label=bnd)
            for n, ls in zip(names, ("-", "--")):
                if n in fms:
                    try: ax.plot(tt, fms[n].bandflux(bnd, tt, zp=25, zpsys=x.zpsys.iloc[0]), ls, c=cols.get(bnd, "k"), lw=1)
                    except Exception: pass
        ax.set_title(f"{T['tns_name']}  solid: {names[0]}  dashed: {names[1]}"); ax.set_xlabel("MJD")
        ax.set_ylabel("flux (zp=25, own system)"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "lc", f"{T['tag']}.png"), dpi=90); plt.close(fig)
    except Exception as e:
        log("   lc plot failed", e)


# ------------------------------------------------------------------------------------------------ C4 redshift
SPEC_RE = re.compile(r"^(z_?sp(ec)?|zsp|zspec|z_spec|zhelio|z_helio|cz|hrv|vhel|v_?hel|zs)$", re.I)
PHOT_RE = re.compile(r"^(z_?ph(ot)?(o)?|zph|zphot|photo_?z|z_?photo|zbest|z_?phot_?(mean|median|mode|best)|zml|z_?ml|zpdf|photz)$", re.I)
GEN_RE = re.compile(r"^(z|redshift|[a-z_]*redshift[a-z_]*)$", re.I)


VIZ_SERVERS = ["vizier.cds.unistra.fr", "vizier.cfa.harvard.edu", "vizier.iucaa.in", "vizier.idia.ac.za"]
_VIZ_GOOD = {"srv": None, "t": 0.0}


def _viz(**kw):
    """Vizier object bound to the first mirror that answers (the main CDS server returned 404 on runners).
    A mirror that answered the probe is reused without re-probing for 10 min (callers reset it on failure)."""
    from astroquery.vizier import Vizier
    if _VIZ_GOOD["srv"] and time.time() - _VIZ_GOOD["t"] < 600:
        return Vizier(vizier_server=_VIZ_GOOD["srv"], **kw)
    for srv in VIZ_SERVERS:
        try:
            v = Vizier(vizier_server=srv, **kw)
            v.get_catalogs("I/239/hip_main")   # tiny probe
            _VIZ_GOOD.update(srv=srv, t=time.time())
            return v
        except Exception:
            continue
    raise Unavailable("VizieR: no mirror reachable")


def _viz_reset():
    _VIZ_GOOD["srv"] = None

def vizier_sweep(T):
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    last = None
    for k in range(3):
        try:
            tl = _viz(columns=["**", "_r"], row_limit=-1, timeout=240).query_region(
                SkyCoord(T["ra"], T["dec"], unit="deg"), radius=3 * u.arcsec)
            break
        except Exception as e:
            last = e; _viz_reset(); time.sleep(10 * (k + 1))
    else:
        raise Unavailable(f"VizieR sweep: {type(last).__name__}: {str(last)[:150]}")
    rows = []
    for name in tl.keys():
        t = tl[name]
        for c in t.colnames:
            kind = "spec" if SPEC_RE.match(c) else "phot" if PHOT_RE.match(c) else "generic" if GEN_RE.match(c) else None
            if kind is None: continue
            unit = str(t[c].unit or "")
            for r in t:
                v = r[c]
                if np.ma.is_masked(v): continue
                try: v = float(v)
                except Exception: continue
                if c.lower() in ("cz", "hrv", "vhel", "v_hel") or "km" in unit: v = v / 299792.458
                rr = r["_r"] if "_r" in t.colnames else np.nan
                rows.append(dict(catalog=name, column=c, kind=kind, unit=unit, z=v,
                                 sep_arcsec=_r_arcsec(rr, t["_r"].unit) if "_r" in t.colnames else np.nan))
    return pd.DataFrame(rows), [k for k in tl.keys()]


def _r_arcsec(v, unit):
    try: v = float(v)
    except Exception: return np.nan
    # astroquery asks VizieR for _r in the unit of the query radius (arcsec here) and the column often has no unit
    u = str(unit or "arcsec")
    if u in ("None", ""): u = "arcsec"
    return v * 3600 if u.startswith("deg") else v if "arcsec" in u else v * 60


def c4_redshift(T, ctx):
    cands = []
    if ctx.get("hostz") is not None:
        cands.append(dict(z=ctx["hostz"][0], src=f"host_z.csv:{ctx['hostz'][1]}", kind="spec"))
    for s in ctx.get("spectra", []):
        try: z = float(s["z"])
        except Exception: continue
        if not s.get("in_window") and str(s.get("cls", "")).upper() in ("GALAXY", "QSO") and 0.001 < z < 1.5 \
                and int(s.get("zwarning") or 0) == 0:
            cands.append(dict(z=z, src=f"{s['survey']} {s['id']} ({s['cls']})", kind="spec"))
    vz_note = ""
    try:
        V, cats = vizier_sweep(T)
        V.to_csv(os.path.join(OUT, "hostz", f"{T['tag']}_vizier.csv"), index=False)
        V = V[(V.z > 0.001) & (V.z < 1.5)]
        for kind in ("spec", "phot"):
            x = V[V.kind == kind]
            if len(x): cands.append(dict(z=float(np.median(x.z)), src=f"VizieR {kind} median of {len(x)}: " +
                                         ",".join(sorted(set(x.catalog)))[:150], kind=kind, z_spread=float(x.z.max() - x.z.min())))
        vz_note = f"VizieR: {len(cats)} catalogues, {len(V)} redshift values"
    except Unavailable as e:
        vz_note = f"VizieR UNAVAILABLE ({str(e)[:120]})"
    spec = [c for c in cands if c["kind"] == "spec"]; phot = [c for c in cands if c["kind"] == "phot"]
    best = spec[0] if spec else (phot[0] if phot else None)
    if spec: ctx["z_spec"] = float(spec[0]["z"])
    ctx["z_best"] = best
    allz = "; ".join(f"{c['kind']} z={c['z']:.4f} [{c['src']}]" for c in cands)
    if best is None:
        return res("C4", "UNAVAILABLE" if "UNAVAILABLE" in vz_note else "INCONCLUSIVE", "no host redshift; " + vz_note)
    mpk = ctx.get("m_peak_G")
    if mpk is None or not np.isfinite(mpk):
        return res("C4", "INCONCLUSIVE", "no Gaia peak magnitude; " + allz, z=best["z"], z_src=best["src"])
    from astropy.cosmology import Planck18
    z = float(best["z"]); dm = float(Planck18.distmod(z).value)
    ebv, ag = ctx.get("ebv"), np.nan
    if ebv is not None and np.isfinite(ebv): ag = 2.59 * ebv
    M = mpk - dm - (ag if np.isfinite(ag) else 0.0)
    m = dict(z=z, z_kind=best["kind"], z_src=best["src"], m_peak_G=mpk, distmod=dm, A_G=ag, M_peak_G=M, all_z=allz[:500])
    note = f"M_G,peak={M:.2f} at z={z:.4f} ({best['kind']}); no K-correction; peak = brightest Gaia transit" + \
           ("" if np.isfinite(ag) else "; MW extinction unavailable (not applied)")
    if -20.5 <= M <= -15.5: return res("C4", "PASS", note, **m)
    if best["kind"] == "phot" and len(spec) == 0:
        # a photo-z can be off by a lot: FAIL only if outside the range by > 1 mag
        if M < -21.5 or M > -14.5: return res("C4", "FAIL", note + " (photo-z)", **m)
        return res("C4", "INCONCLUSIVE", note + " (photo-z, outside range by < 1 mag)", **m)
    return res("C4", "FAIL", note, **m)


def mw_ebv(T):
    txt = http("https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust", dict(locstr=f"{T['ra']:.6f} {T['dec']:.6f} equ j2000",
                                                                            regSize="2.0"), timeout=60, tries=2)
    m = re.search(r"<refPixelValueSandF>\s*([0-9.]+)", txt)
    if not m: raise Unavailable("IRSA dust: no SandF value")
    return float(m.group(1))


# ------------------------------------------------------------------------------------------------ C5 radio, C9 host AGN
_catok = {}


def vizier_cat(cat, T, radius_arcsec, columns=("**", "_r")):
    """(table or None).  Raises Unavailable if the service or the catalogue identifier fails."""
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if cat not in _catok:
        try:
            tl = _viz(row_limit=1, timeout=120).get_catalogs(cat)
            _catok[cat] = len(tl) > 0
        except Exception as e:
            _viz_reset(); _catok[cat] = f"{type(e).__name__}: {str(e)[:100]}"
    if _catok[cat] is not True: raise Unavailable(f"{cat}: catalogue not reachable ({_catok[cat]})")
    last = None
    for k in range(3):
        try:
            tl = _viz(columns=list(columns), row_limit=-1, timeout=180).query_region(
                SkyCoord(T["ra"], T["dec"], unit="deg"), radius=radius_arcsec * u.arcsec, catalog=cat)
            return tl[0] if len(tl) else None
        except Exception as e:
            last = e; _viz_reset(); time.sleep(5 * (k + 1))
    raise Unavailable(f"{cat}: {type(last).__name__}: {str(last)[:120]}")


RADIO = [("VLASS1", "J/ApJS/255/30"), ("FIRST", "VIII/92"), ("NVSS", "VIII/65")]


def c5_radio(T, ctx):
    found, unav = {}, []
    for lab, cat in RADIO:
        try:
            t = vizier_cat(cat, T, 5.0)
            found[lab] = 0 if t is None else len(t)
            if t is not None and len(t):
                fcol = [c for c in t.colnames if re.match(r"^(Ftot|Fint|S1\.4|Fpeak|Total_flux|Flux)$", c, re.I)]
                found[lab + "_flux"] = str(t[fcol[0]][0]) + " " + str(t[fcol[0]].unit) if fcol else "?"
        except Unavailable as e:
            unav.append(str(e)); found[lab] = None
    if all(found.get(l) is None for l, _ in RADIO): return res("C5", "UNAVAILABLE", " | ".join(unav))
    v, f, n = found.get("VLASS1"), found.get("FIRST"), found.get("NVSS")
    desc = ", ".join(f"{l}={'n/a' if found.get(l) is None else found[l]}" for l, _ in RADIO)
    if v and not f and not n and (f is not None or n is not None):
        out = res("C5", "NOTE", f"VLASS source with no FIRST/NVSS counterpart (new radio source after ~2011; could be a SN or an AGN): {desc}", **found)
    elif v or f or n:
        out = res("C5", "NOTE", f"persistent radio source (host star formation or AGN): {desc}", **found)
    else:
        out = res("C5", "INCONCLUSIVE", f"no radio source within 5\": {desc}" + (" | " + " | ".join(unav) if unav else ""), **found)
    return out


def c9_agn(T, ctx):
    flags, ok, unav, m = [], [], [], {}
    try:
        t = vizier_cat("II/328/allwise", T, 3.0)
        if t is not None and len(t):
            if np.ma.is_masked(t["W1mag"][0]) or np.ma.is_masked(t["W2mag"][0]): raise ValueError("W1/W2 masked")
            w1, w2 = float(t["W1mag"][0]), float(t["W2mag"][0])
            m.update(W1=w1, W2=w2, W1_W2=w1 - w2)
            (flags if w1 - w2 >= 0.8 else ok).append(f"AllWISE W1-W2={w1 - w2:.2f}")
        else: ok.append("no AllWISE source")
    except (Unavailable, KeyError, ValueError) as e: unav.append(f"AllWISE: {str(e)[:100]}")
    try:
        t = vizier_cat("VII/294", T, 3.0)
        if t is not None and len(t):
            tp = t["Type"][0] if "Type" in t.colnames else "?"
            flags.append(f"Milliquas match (type {tp})"); m["milliquas"] = str(tp)
        else: ok.append("no Milliquas match")
    except Unavailable as e: unav.append(f"Milliquas: {str(e)[:100]}")
    q = [s for s in ctx.get("spectra", []) if str(s.get("cls", "")).upper() == "QSO"]
    if q: flags.append("spectral class QSO in " + ",".join(f"{s['survey']} {s['id']}" for s in q))
    if flags: return res("C9", "FAIL", "AGN indicator(s): " + "; ".join(flags) + (" | " + " | ".join(unav) if unav else ""), **m)
    if ok and not unav: return res("C9", "PASS", "no AGN indicator: " + "; ".join(ok), **m)
    if ok: return res("C9", "INCONCLUSIVE", "; ".join(ok) + " | unavailable: " + " | ".join(unav), **m)
    return res("C9", "UNAVAILABLE", " | ".join(unav), **m)


# ------------------------------------------------------------------------------------------------ C7, C8
def c7_quiescence(T, ctx):
    lc, alc = ctx.get("lc"), ctx.get("atlas")
    if lc is None and alc is None: return res("C7", "UNAVAILABLE", "no light curve")
    m, bad, good = {}, [], []
    if lc is not None:
        g = lc[(lc.band == "g") & lc.quiet]
        if len(g) >= 10:
            rs = 1.4826 * np.median(np.abs(g.flux - np.median(g.flux)))
            z = (g.flux - np.median(g.flux)) / max(rs, 1e-9)
            hi = g[z > 5]
            days = np.unique(np.floor(hi.mjd / 10))           # distinct 10-day groups
            w = lc[(lc.band == "g") & ~lc.quiet]
            pk = float(((w.flux - np.median(g.flux)) / max(rs, 1e-9)).max()) if len(w) else np.nan
            m.update(gaia_quiet_n=len(g), gaia_quiet_out5=len(hi), gaia_quiet_groups=len(days), gaia_flare_peak_sig=pk)
            (bad if len(days) >= 2 else good).append(f"Gaia G quiet transits: {len(hi)} >5 robust-sigma highs in {len(days)} episodes (flare peak {pk:.0f} sigma)")
        else:
            m["gaia_quiet_n"] = len(g)
    if alc is not None:
        b = alc[alc.base]
        if len(b) >= 10:
            snr = b.flux / b.err
            f5 = float((snr > 5).mean()); m.update(atlas_base_n=len(b), atlas_base_det5_frac=f5)
            (bad if f5 >= 0.1 else good if f5 < 0.05 else []).append(f"ATLAS baseline S/N>5 fraction {f5:.3f} of {len(b)} nights")
    if bad: return res("C7", "FAIL", "repeated activity outside the flare: " + "; ".join(bad + good), **m)
    if good: return res("C7", "PASS", "quiet outside the flare: " + "; ".join(good), **m)
    return res("C7", "INCONCLUSIVE", "too few baseline points", **m)


def c8_colour(T, ctx):
    lc = ctx.get("lc")
    if lc is None: return res("C8", "UNAVAILABLE", "no Gaia light curve")
    tpk = T["mjd_peak"]
    w = lc[(lc.mjd >= T["mjd_nondet"]) & (lc.mjd <= tpk + 120)]
    bp, rp = w[w.band == "bp"].sort_values("mjd"), w[w.band == "rp"].sort_values("mjd")
    rows = []
    for _, r in bp.iterrows():
        if len(rp) == 0: break
        j = np.argmin(np.abs(rp.mjd.values - r.mjd))
        if abs(rp.mjd.values[j] - r.mjd) > 0.1: continue
        fb, eb, fr, er = r.dflux, r.derr, rp.dflux.values[j], rp.derr.values[j]
        if fb / eb < 3 or fr / er < 3: continue
        col = -2.5 * np.log10(fb / fr) + ZP["bp"] - ZP["rp"]
        ec = 1.0857 * np.hypot(eb / fb, er / fr)
        rows.append(dict(mjd=r.mjd, col=col, ecol=ec))
    C = pd.DataFrame(rows)
    if len(C) < 3 or (C.mjd.max() - C.mjd.min()) < 15:
        return res("C8", "INCONCLUSIVE", f"{len(C)} BP/RP epochs with S/N>3 spanning {0 if C.empty else C.mjd.max() - C.mjd.min():.0f} d", n=len(C))
    C.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_colour.csv"), index=False)
    wgt = 1 / C.ecol ** 2; x = C.mjd - tpk
    A = np.column_stack([np.ones(len(C)), x]); cov = np.linalg.inv(A.T @ (A * wgt.values[:, None]))
    p = cov @ (A.T @ (wgt * C.col)); chi = float(np.sum(wgt * (C.col - A @ p) ** 2)); dof = max(1, len(C) - 2)
    cov *= max(1.0, chi / dof); sl, esl = float(p[1]), float(np.sqrt(cov[1, 1]))
    span = float(x.max() - x.min()); dcol = sl * span
    m = dict(n=len(C), slope_mag_per_day=sl, slope_err=esl, span_d=span, d_colour=dcol, colour_at_peak=float(p[0]))
    if sl / esl > 2 and dcol > 0.2: return res("C8", "PASS", f"reddens by {dcol:.2f} mag over {span:.0f} d ({sl / esl:.1f} sigma)", **m)
    if sl + 2 * esl < 0.002: return res("C8", "FAIL", f"no reddening: slope {sl * 100:.2f}+-{esl * 100:.2f} mag/100 d", **m)
    return res("C8", "INCONCLUSIVE", f"slope {sl * 100:.2f}+-{esl * 100:.2f} mag/100 d over {span:.0f} d", **m)


# ------------------------------------------------------------------------------------------------ C10-C15
MAST = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/"
PS1_SYS = 0.030          # arcsec per axis: PS1 DR2 mean-position systematic floor (Magnier+2020: ~0.02-0.05")
FRAME_TIE = 0.010        # arcsec per axis: PS1 DR2 (Gaia DR1/DR2-calibrated) vs Gaia DR4 frame tie
PS1_FILT = {1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}
BUDGET_S = 540           # per-object seconds after which the slow optional lookups (C12-C14) are skipped


def with_timeout(fn, secs):
    """Run fn() in a daemon thread; Unavailable if it does not finish in secs (the thread is abandoned)."""
    import threading
    box = {}
    def run():
        try: box["v"] = fn()
        except BaseException as e: box["e"] = e
    th = threading.Thread(target=run, daemon=True); th.start(); th.join(secs)
    if th.is_alive(): raise Unavailable(f"timed out after {secs} s")
    if "e" in box: raise box["e"]
    return box.get("v")


def _csv(txt):
    txt = txt.strip()
    if not txt: return pd.DataFrame()
    return pd.read_csv(io.StringIO(txt))


def ps1_mean(T, ctx):
    """PS1 DR2 mean-table objects within 3" (cached in ctx).  Unavailable on failure / outside the PS1 sky."""
    if "ps1_mean" in ctx:
        if isinstance(ctx["ps1_mean"], Exception): raise ctx["ps1_mean"]
        return ctx["ps1_mean"]
    if T["dec"] < -30.5:
        ctx["ps1_mean"] = None; return None
    try:
        cols = ["objID", "raMean", "decMean", "raMeanErr", "decMeanErr", "nDetections", "epochMean", "qualityFlag",
                "gMeanPSFMag", "rMeanPSFMag", "rMeanKronMag", "iMeanPSFMag", "iMeanKronMag"]
        txt = http(MAST + "mean.csv", dict(ra=f"{T['ra']:.7f}", dec=f"{T['dec']:.7f}", radius=f"{3.0 / 3600:.7f}",
                                           columns="[" + ",".join(cols) + "]", pagesize="200"), timeout=60, tries=2)
        if txt.lstrip().startswith(("<", "{")): raise Unavailable("MAST: unexpected reply " + txt[:120])
        d = _csv(txt)
        if len(d):
            d = d.replace(-999.0, np.nan)
            d = d[np.isfinite(d.raMean) & np.isfinite(d.decMean)].copy()
            d["sep"] = sep_arcsec(T["ra"], T["dec"], d.raMean.values, d.decMean.values)
            psk_i, psk_r = d.iMeanPSFMag - d.iMeanKronMag, d.rMeanPSFMag - d.rMeanKronMag
            d["psf_kron"] = psk_i.where(np.isfinite(psk_i), psk_r)
            d["extended"] = d.psf_kron > 0.05
            d = d.sort_values("sep").reset_index(drop=True)
        ctx["ps1_mean"] = d
        return d
    except Exception as e:
        ctx["ps1_mean"] = e if isinstance(e, Unavailable) else Unavailable(f"MAST mean: {type(e).__name__}: {str(e)[:150]}")
        raise ctx["ps1_mean"]


def gaia_mean_pos(T):
    """Gaia DR4 mean position (deg) and errors (mas) for the source; falls back to the target-table position."""
    import requests
    q = f"SELECT ra, dec, ra_error, dec_error, ra_dec_corr, ref_epoch FROM gaiadr4.gaia_source WHERE source_id = {int(T['source_id'])}"
    try:
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=60, headers=UA,
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        d = _csv(r.text) if r.status_code < 400 else pd.DataFrame()
        if len(d) and np.isfinite(d.ra.iloc[0]):
            x = d.iloc[0]
            return (float(x.ra), float(x.dec), float(x.ra_error) if np.isfinite(x.ra_error) else 1.0,
                    float(x.dec_error) if np.isfinite(x.dec_error) else 1.0,
                    float(x.ra_dec_corr) if np.isfinite(x.ra_dec_corr) else 0.0, "gaiadr4.gaia_source")
    except Exception as e:
        log("   Gaia TAP position failed:", str(e)[:120])
    return float(T["ra"]), float(T["dec"]), 1.0, 1.0, 0.0, "target table (assumed 1 mas)"


def c10_nucleus(T, ctx):
    d = ps1_mean(T, ctx)
    if d is None: return res("C10", "INCONCLUSIVE", "outside the Pan-STARRS 3pi footprint (dec < -30): no nucleus position")
    if not len(d): return res("C10", "INCONCLUSIVE", "no Pan-STARRS DR2 object within 3\" (no nucleus position)")
    ext = d[d.extended]
    hostrow = ext.iloc[0] if len(ext) else d.iloc[0]
    pk = "n/a" if not np.isfinite(hostrow.psf_kron) else f"{hostrow.psf_kron:.2f}"
    ndet = int(hostrow.nDetections) if np.isfinite(hostrow.nDetections) else -1
    hnote = (f"nucleus = PS1 objID {int(hostrow.objID)} ({'extended' if hostrow.extended else 'NOT extended: star/QSO/compact host?'}, "
             f"PSF-Kron={pk}, {ndet} det, {hostrow.sep:.2f}\" from the Gaia position)")
    ra_g, de_g, era, ede, rho, gsrc = gaia_mean_pos(T)
    cd = np.cos(np.radians(hostrow.decMean))
    b = np.array([((ra_g - hostrow.raMean + 180) % 360 - 180) * cd * 3600, (de_g - hostrow.decMean) * 3600])   # Gaia mean - nucleus, arcsec
    Cg = np.array([[era ** 2, rho * era * ede], [rho * era * ede, ede ** 2]]) / 1e6
    e1 = float(hostrow.raMeanErr) if np.isfinite(hostrow.raMeanErr) else 0.05
    e2 = float(hostrow.decMeanErr) if np.isfinite(hostrow.decMeanErr) else 0.05
    Cp = np.diag([e1 ** 2 + PS1_SYS ** 2 + FRAME_TIE ** 2, e2 ** 2 + PS1_SYS ** 2 + FRAME_TIE ** 2])
    m = dict(ps1_objid=str(int(hostrow.objID)), ps1_extended=bool(hostrow.extended), ps1_psf_kron=hostrow.psf_kron,
             ps1_ra=hostrow.raMean, ps1_dec=hostrow.decMean, ps1_pos_err=float(np.hypot(e1, e2)), gaia_pos_src=gsrc,
             gaia_mean_minus_nucleus_arcsec=float(np.hypot(*b)))
    c2 = ctx.get("c2")
    if c2 is None:
        return res("C10", "INCONCLUSIVE", f"no C2 flare photocentre shift, so the transient position is unknown; the Gaia mean "
                   f"position (host+flare blend) is {np.hypot(*b):.3f}\" from the nucleus; {hnote}", **m)
    par, cov = c2["par"], c2["cov"]
    if c2["med_al"] < 1000:
        # AL values are residuals about the DR4 source solution: quiet photocentre = Gaia mean + (dA, dD)
        J = np.array([[1, 0, 0, 0, 1, 0], [0, 1, 0, 0, 0, 1]], float); how = "quiet offset from C2 fit"
    else:
        f = c2["fbar"]; J = np.array([[0, 0, 0, 0, 1 - f, 0], [0, 0, 0, 0, 0, 1 - f]], float); how = f"(1-fbar) s, fbar={f:.3f}"
    v = J @ par / 1000.0; Cv = J @ cov @ J.T / 1e6
    off = b + v; C = Cg + Cp + Cv
    sep = float(np.hypot(*off))
    try: zsig = float(np.sqrt(off @ np.linalg.solve(C, off)))
    except np.linalg.LinAlgError: zsig = np.nan
    u = off / sep if sep > 0 else np.array([1.0, 0.0])
    esep = float(np.sqrt(u @ C @ u)); smaj = float(np.sqrt(max(np.linalg.eigvalsh(C)[-1], 0)))
    m.update(offset_arcsec=sep, offset_err_arcsec=esep, offset_sig=zsig, offset_pa_deg=float(np.degrees(np.arctan2(off[0], off[1])) % 360),
             sig_major_arcsec=smaj, c2_term=how, transient_minus_gaia_mean_mas=float(np.hypot(*v) * 1000))
    zb = ctx.get("z_best"); kpc = ""
    if zb is not None and np.isfinite(zb.get("z", np.nan)) and zb["z"] > 0:
        from astropy.cosmology import Planck18
        s_kpc = float(Planck18.angular_diameter_distance(zb["z"]).to("kpc").value * np.pi / 648000)
        m.update(offset_kpc=sep * s_kpc, offset_kpc_err=esep * s_kpc, kpc_per_arcsec=s_kpc)
        kpc = f" = {sep * s_kpc:.2f}+-{esep * s_kpc:.2f} kpc at z={zb['z']:.4f} ({zb['kind']})"
    contam = " | caution: PS1 detected the flare (C11), so the PS1 mean position may include transient light" \
        if ctx.get("ps1_window_det", 0) > 0 else ""
    txt = f"transient-nucleus offset {sep:.3f}+-{esep:.3f}\"{kpc} ({zsig:.1f} sigma); {hnote}{contam}"
    if not hostrow.extended:
        return res("C10", "INCONCLUSIVE", "nearest PS1 object is not extended, nucleus undefined: " + txt, **m)
    if np.isfinite(zsig) and zsig > 3 and sep > 0.1: return res("C10", "PASS", "off-nuclear: " + txt, **m)
    if (not np.isfinite(zsig) or zsig <= 3) and sep < 0.05 and smaj < 0.05:
        return res("C10", "FAIL", "nuclear (consistent with 0 within 0.05\"): " + txt, **m)
    return res("C10", "INCONCLUSIVE", txt, **m)


def c11_ps1det(T, ctx):
    d = ps1_mean(T, ctx)
    if d is None: return res("C11", "INCONCLUSIVE", "outside the Pan-STARRS 3pi footprint (dec < -30)", n_det=0)
    if not len(d): return res("C11", "INCONCLUSIVE", "no Pan-STARRS DR2 object within 3\"", n_det=0)
    near = d[d.sep < 1.5]
    if near.empty: return res("C11", "INCONCLUSIVE", f"nearest PS1 object {d.sep.iloc[0]:.2f}\" away (> 1.5\")", n_det=0)
    oid = int(near.objID.iloc[0])
    cols = ["objID", "detectID", "filterID", "obsTime", "ra", "dec", "psfFlux", "psfFluxErr", "psfQfPerfect", "infoFlag"]
    txt = http(MAST + "detection.csv", dict(objID=str(oid), columns="[" + ",".join(cols) + "]", pagesize="5000"),
               timeout=90, tries=2)
    if txt.lstrip().startswith(("<", "{")): raise Unavailable("MAST detection: unexpected reply " + txt[:120])
    x = _csv(txt)
    if x.empty: return res("C11", "INCONCLUSIVE", f"PS1 objID {oid}: no detections returned", n_det=0, ps1_objid=str(oid))
    x = x[(x.psfFlux > 0) & (x.psfFluxErr > 0) & (x.psfQfPerfect > 0.85)].copy()
    x["mjd"] = x.obsTime.astype(float); x["band"] = x.filterID.map(PS1_FILT)
    x["flux"] = x.psfFlux * 1e6; x["err"] = x.psfFluxErr * 1e6           # Jy -> uJy (AB zp 23.9)
    x = x[x.band.notna()]
    tnd, tpk = T["mjd_nondet"], T["mjd_peak"]
    base = (x.mjd < tnd - 30) | (x.mjd > tpk + 400); win = (x.mjd >= tnd - 30) & (x.mjd <= tpk + 100)
    rows, per = [], []
    for b, y in x.groupby("band"):
        q = y[base[y.index]]
        nw = int(win[y.index].sum())
        if len(q) < 3:
            per.append(f"{b}: {nw} in window, {len(q)} baseline (too few to subtract)"); continue
        h = float(np.median(q.flux)); s = float(1.4826 * np.median(np.abs(q.flux - h)))
        w = y[win[y.index]].copy(); w["dflux"] = w.flux - h; w["derr"] = np.hypot(w.err, s)
        rows.append(w); per.append(f"{b}: {nw} in window, {len(q)} baseline")
    W = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["mjd", "band", "dflux", "derr"])
    nwin = int(win.sum()); ndet5 = int((W.dflux / W.derr > 5).sum()) if len(W) else 0
    ctx["ps1"] = W[["mjd", "band", "dflux", "derr"]] if len(W) else None
    ctx["ps1_window_det"] = ndet5
    x.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_ps1det.csv"), index=False)
    m = dict(ps1_objid=str(oid), n_det=len(x), n_baseline=int(base.sum()), n_window=nwin, n_window_used=len(W),
             n_window_s5=ndet5, mjd_first=float(x.mjd.min()) if len(x) else np.nan, mjd_last=float(x.mjd.max()) if len(x) else np.nan)
    note = f"PS1 objID {oid}: {len(x)} good detections MJD {m['mjd_first']:.0f}-{m['mjd_last']:.0f}; " + "; ".join(per)
    if ndet5 >= 1: return res("C11", "PASS", f"{ndet5} PS1 epochs show the flare at S/N>5 (added to C3): " + note, **m)
    if len(W): return res("C11", "INCONCLUSIVE", f"{len(W)} PS1 epochs in the window, none at S/N>5 (added to C3): " + note, **m)
    return res("C11", "INCONCLUSIVE", "no PS1 epochs in the flare window: " + note, **m)


def c12_asassn(T, ctx):
    mpk = ctx.get("m_peak_G")
    if mpk is None or not np.isfinite(mpk) or mpk >= 18:
        return res("C12", "INCONCLUSIVE", f"not run: Gaia peak G={'n/a' if mpk is None else f'{mpk:.2f}'} is not < 18 (ASAS-SN depth)",
                   m_peak_G=mpk if mpk is not None else np.nan)
    try:
        from pyasassn.client import SkyPatrolClient
    except Exception as e:
        return res("C12", "UNAVAILABLE", f"pyasassn not installed ({type(e).__name__})")
    def go():
        cl = SkyPatrolClient(verbose=False)
        idx = cl.cone_search(T["ra"], T["dec"], radius=5, units="arcsec", catalog="master_list")
        if idx is None or len(idx) == 0: return None, None
        lcs = cl.cone_search(T["ra"], T["dec"], radius=5, units="arcsec", catalog="master_list", download=True)
        return idx, lcs
    try:
        idx, lcs = with_timeout(go, 150)
    except Exception as e:
        raise Unavailable(f"ASAS-SN Sky Patrol: {type(e).__name__}: {str(e)[:150]}")
    if idx is None:
        return res("C12", "INCONCLUSIVE", "no ASAS-SN Sky Patrol v2 catalogue source within 5\" (v2 serves light curves only for "
                   "catalogued sources; a forced light curve at this position needs the Sky Patrol web form)", n_src=0)
    if lcs is None or not hasattr(lcs, "data") or len(lcs.data) == 0:
        return res("C12", "INCONCLUSIVE", f"{len(idx)} Sky Patrol source(s) within 5\" but no light-curve points", n_src=len(idx))
    a = lcs.data.copy()
    ida = idx.copy(); ida["sep"] = sep_arcsec(T["ra"], T["dec"], ida.ra_deg.values, ida.dec_deg.values)
    best = ida.sort_values("sep").iloc[0]
    a = a[a.asas_sn_id == best.asas_sn_id] if "asas_sn_id" in a else a
    if "quality" in a: a = a[a.quality.astype(str) == "G"]
    a = a[np.isfinite(a.flux) & (a.flux_err > 0)].copy()
    a["mjd"] = a.jd - 2400000.5
    a.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_asassn.csv"), index=False)
    tnd, tpk = T["mjd_nondet"], T["mjd_peak"]
    nwin = nb = n5 = nb5 = 0; per = []
    for f, y in a.groupby("phot_filter"):
        bs = y[(y.mjd < tnd - 30) | (y.mjd > tpk + 400)]; w = y[(y.mjd >= tnd) & (y.mjd <= tpk + 60)]
        if len(bs) < 10: per.append(f"{f}: {len(bs)} baseline (too few)"); continue
        h = float(np.median(bs.flux)); s = float(1.4826 * np.median(np.abs(bs.flux - h)))
        zb = (bs.flux - h) / np.hypot(bs.flux_err, s); zw = (w.flux - h) / np.hypot(w.flux_err, s)
        nb += len(bs); nb5 += int((zb > 5).sum()); nwin += len(w); n5 += int((zw > 5).sum())
        per.append(f"{f}: {int((zw > 5).sum())}/{len(w)} window epochs >5 sigma, {int((zb > 5).sum())}/{len(bs)} baseline")
    m = dict(asassn_id=str(best.asas_sn_id), src_sep_arcsec=float(best.sep), n_window=nwin, n_window_s5=n5,
             n_baseline=nb, baseline_s5_frac=(nb5 / nb) if nb else np.nan)
    note = f"Sky Patrol source {best.asas_sn_id} at {best.sep:.1f}\": " + "; ".join(per)
    if nb and nb5 / nb >= 0.1: return res("C12", "FAIL", "repeated activity in the ASAS-SN baseline: " + note, **m)
    if n5 >= 2 and (not nb or nb5 / nb < 0.05): return res("C12", "PASS", "flare detected by ASAS-SN, quiet baseline: " + note, **m)
    return res("C12", "INCONCLUSIVE", note, **m)


def c13_neowise(T, ctx):
    q = ("SELECT mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact, saa_sep, moon_masked, cc_flags, nb, na "
         f"FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{T['ra']:.7f},{T['dec']:.7f},{3.0 / 3600:.7f}))=1")
    import requests
    last = None
    for k in range(2):
        try:
            r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", timeout=150, headers=UA,
                              data=dict(QUERY=q, FORMAT="csv", LANG="ADQL", REQUEST="doQuery"))
            if r.status_code >= 400 or r.text.lstrip().startswith("<"): raise RuntimeError(f"HTTP {r.status_code} {r.text[:120]!r}")
            d = pd.read_csv(io.StringIO(r.text), dtype={"moon_masked": str, "cc_flags": str}); break
        except Exception as e:
            last = e; time.sleep(5)
    else:
        raise Unavailable(f"IRSA TAP neowiser_p1bs_psd: {type(last).__name__}: {str(last)[:150]}")
    if d.empty: return res("C13", "INCONCLUSIVE", "no NEOWISE-R single-exposure detections within 3\"", n_exp=0)
    d["moon_masked"] = d.moon_masked.fillna("").astype(str).str.zfill(2); d["cc_flags"] = d.cc_flags.fillna("").astype(str).str.zfill(4)
    d = d[(d.qual_frame > 0) & (d.qi_fact > 0) & (d.saa_sep > 0) & (d.moon_masked == "00") & (d.nb <= 1) & (d.na == 0)].copy()
    d = d.sort_values("mjd").reset_index(drop=True)
    if d.empty: return res("C13", "INCONCLUSIVE", "no NEOWISE-R exposures pass quality cuts", n_exp=0)
    d["visit"] = np.cumsum(np.r_[0, np.diff(d.mjd.values) > 50])
    V = []
    for v, y in d.groupby("visit"):
        row = dict(visit=int(v), mjd=float(y.mjd.median()), n=len(y))
        for b, fl in (("w1", 0), ("w2", 1)):
            yy = y[np.isfinite(y[f"{b}mpro"]) & np.isfinite(y[f"{b}sigmpro"]) & (y.cc_flags.str[fl] == "0")]
            if len(yy) < 3: row[f"{b}_f"] = row[f"{b}_e"] = np.nan; continue
            f = 10 ** (-0.4 * yy[f"{b}mpro"].values)
            e_phot = float(np.median(yy[f"{b}sigmpro"].values) / 1.0857 * np.median(f) / np.sqrt(len(f)))
            e_sc = float(1.2533 * np.std(f, ddof=1) / np.sqrt(len(f)))
            row[f"{b}_f"] = float(np.median(f)); row[f"{b}_e"] = max(e_phot, e_sc)
        V.append(row)
    V = pd.DataFrame(V); V.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_neowise_visits.csv"), index=False)
    tnd, tpk = T["mjd_nondet"], T["mjd_peak"]
    pre = V[V.mjd < tnd - 30]; late = V[V.mjd > tpk + 4 * 365.25]; echo = V[(V.mjd >= tpk + 182) & (V.mjd <= tpk + 1096)]
    bl, bname = (pre, "pre-flare") if len(pre) >= 1 else ((late, "late (>4 yr after peak)") if len(late) >= 2 else (None, ""))
    m = dict(n_exp=len(d), n_visits=len(V), n_pre=len(pre), n_echo_visits=len(echo), baseline=bname)
    if bl is None or echo.empty:
        return res("C13", "INCONCLUSIVE", f"{len(V)} NEOWISE-R visits: {len(pre)} pre-flare, {len(echo)} in 0.5-3 yr after peak, "
                   f"{len(late)} late: no usable baseline/echo window", **m)
    sig = {}; dmag = {}; per = []
    for b in ("w1", "w2"):
        bb = bl[np.isfinite(bl[f"{b}_f"])]
        if bb.empty: continue
        w = 1 / bb[f"{b}_e"] ** 2; fb = float(np.sum(w * bb[f"{b}_f"]) / w.sum()); efb = float(1 / np.sqrt(w.sum()))
        sb = float(np.std(bb[f"{b}_f"], ddof=1)) if len(bb) >= 2 else 0.0
        ee = echo[np.isfinite(echo[f"{b}_f"])]
        z = (ee[f"{b}_f"] - fb) / np.sqrt(ee[f"{b}_e"] ** 2 + efb ** 2 + sb ** 2)
        sig[b] = pd.Series(z.values, index=ee.mjd.values)
        dmag[b] = float(-2.5 * np.log10(max(ee[f"{b}_f"].max(), 1e-30) / fb)) if len(ee) else np.nan
        m[f"{b}_max_sig"] = float(z.max()) if len(z) else np.nan; m[f"{b}_max_dmag"] = dmag[b]
        m[f"{b}_baseline_rel_scatter"] = sb / fb if fb > 0 else np.nan
        per.append(f"{b.upper()}: max excess {m[f'{b}_max_sig']:.1f} sigma, brightest {dmag[b]:+.2f} mag vs {bname} baseline")
    if not sig: return res("C13", "INCONCLUSIVE", "no usable W1/W2 photometry", **m)
    strong = [b for b, z in sig.items() if (z > 5).sum() >= 2 and (z[z > 5].index.max() - z[z > 5].index.min()) >= 300
              and np.isfinite(dmag[b]) and dmag[b] <= -0.3]
    anyex = [b for b, z in sig.items() if (z > 3).any()]
    note = f"{len(echo)} visits 0.5-3 yr after peak; " + "; ".join(per)
    if strong: return res("C13", "FAIL", f"strong long mid-IR echo in {','.join(strong).upper()} (favours a nuclear flare / dusty AGN or TDE): " + note, **m)
    if anyex: return res("C13", "INCONCLUSIVE", "weak or short mid-IR excess (SNe IIn can also show this): " + note, **m)
    return res("C13", "PASS", "no mid-IR echo: " + note, **m)


def c14_xray(T, ctx):
    from astropy.coordinates import SkyCoord
    l = float(SkyCoord(T["ra"], T["dec"], unit="deg").galactic.l.deg)
    hits, unav, m, cover = [], [], {}, []
    for lab, cat in (("eRASS1", "J/A+A/682/A34/erass1-m"), ("2RXS", "J/A+A/588/A103/cat2rxs")):
        if lab == "eRASS1" and not (179.944 <= l <= 359.944):
            m["eRASS1"] = "outside footprint"; cover.append(f"eRASS1: outside the eROSITA-DE sky (l={l:.0f})"); continue
        try:
            t = vizier_cat(cat, T, 15.0)
            n = 0 if t is None else len(t); m[lab] = n; cover.append(f"{lab}: {n} within 15\"")
            if n:
                seps = [_r_arcsec(x, t["_r"].unit) for x in t["_r"]] if "_r" in t.colnames else [np.nan]
                i0 = int(np.nanargmin(seps)) if np.isfinite(seps).any() else 0
                r0 = t[i0]; sep = seps[i0]
                extc = "EXT" if "EXT" in t.colnames else ("Ext" if "Ext" in t.colnames else None)
                ext = float(r0[extc]) if extc and not np.ma.is_masked(r0[extc]) else 0.0
                fl = [c for c in t.colnames if re.match(r"^(ML_?)?Flux(_?1|_?P1)?$|^CRate$", c, re.I)]
                hits.append(f"{lab} source at {sep:.1f}\"" + (f" ({fl[0]}={r0[fl[0]]})" if fl else "") + (" extended (cluster?)" if ext > 0 else ""))
                m[lab + "_sep"] = sep; m[lab + "_ext"] = ext
        except Unavailable as e:
            unav.append(str(e)[:120]); m[lab] = None
    if all(m.get(k) is None for k in ("eRASS1", "2RXS")) or (m.get("eRASS1") == "outside footprint" and m.get("2RXS") is None):
        return res("C14", "UNAVAILABLE", " | ".join(unav + cover))
    if hits:
        return res("C14", "INCONCLUSIVE", "AGN flag: X-ray source within 15\" (" + "; ".join(hits) + "); could also be a cluster "
                   "or star (positional errors: eRASS1 ~5\", 2RXS ~10-20\")", agn_flag=True, **m)
    return res("C14", "PASS", "no X-ray AGN flag: " + "; ".join(cover) + (" | " + " | ".join(unav) if unav else ""), agn_flag=False, **m)


def c15_spectra(T, ctx):
    out, unav = [], []
    try:
        t = vizier_cat("VII/259/spectra", T, 3.6)
        for r in (t if t is not None else []):
            g = lambda c: None if c not in t.colnames or np.ma.is_masked(r[c]) else r[c]
            mj = g("MJD.V") or g("MJD.R"); z = g("z"); qz = g("q_z")
            out.append(dict(survey="6dFGS", id=str(g("SpecID")), release="DR3", mjd=float(mj) if mj is not None else np.nan,
                            cls=("GALAXY" if 3 <= int(qz) <= 5 else "STAR" if int(qz) == 6 else f"q_z={qz}") if qz is not None else "q_z=?",
                            z=float(z) if z is not None else None,
                            zwarning=0 if qz is not None and 3 <= int(qz) <= 5 else 1, epoch="6dFGS 2001-2009",
                            sep=_r_arcsec(r["_r"], t["_r"].unit),
                            url=str(g("FITS")) if str(g("FITS") or "").startswith("http") else ""))
    except Unavailable as e: unav.append(str(e)[:120])
    try:
        t = vizier_cat("VII/250/2dfgrs", T, 3.6)
        for r in (t if t is not None else []):
            g = lambda c: None if c not in t.colnames or np.ma.is_masked(r[c]) else r[c]
            z, qz, seq = g("z"), g("q_z"), g("SeqNum"); mj = np.nan
            try:
                sp = _viz(columns=["SeqNum", "ObsDate"], timeout=60).query_constraints(catalog="VII/250/spectra", SeqNum=f"={int(seq)}")
                if len(sp) and len(sp[0]):
                    from astropy.time import Time
                    mj = float(min(Time(str(x).replace(" ", "")[:10]).mjd for x in sp[0]["ObsDate"]))
            except Exception: _viz_reset()
            out.append(dict(survey="2dFGRS", id=str(g("Name") or seq), release="final", mjd=mj,
                            cls="GALAXY" if qz is not None and int(qz) >= 3 else f"q_z={qz}", z=float(z) if z is not None else None,
                            zwarning=0 if qz is not None and int(qz) >= 3 else 1, epoch="2dFGRS 1997-2002",
                            sep=_r_arcsec(r["_r"], t["_r"].unit), url=""))
    except Unavailable as e: unav.append(str(e)[:120])
    ctx["c15_spectra"] = out
    if len(unav) == 2: return res("C15", "UNAVAILABLE", " | ".join(unav))
    m = dict(n_6dfgs=sum(s["survey"] == "6dFGS" for s in out), n_2dfgrs=sum(s["survey"] == "2dFGRS" for s in out))
    tail = (" | unavailable: " + " | ".join(unav)) if unav else ""
    if not out: return res("C15", "INCONCLUSIVE", "no 6dFGS/2dFGRS spectrum within 3.6\"" + tail, **m)
    inw = [s for s in out if np.isfinite(s["mjd"]) and T["mjd_nondet"] <= s["mjd"] <= T["mjd_peak"] + 150]
    desc = "; ".join(f"{s['survey']} {s['id']} z={s['z']} {s['cls']} sep={s['sep']:.1f}\" ({s['epoch']})" for s in out)
    if inw: return res("C15", "REVIEW", "spectrum during the flare (passed to C1): " + desc + tail, **m)
    return res("C15", "INCONCLUSIVE", "host spectra only, taken years before the flare (redshift passed to C1/C4): " + desc + tail, **m)


# ------------------------------------------------------------------------------------------------ driver
CHECKS = ["C1", "C2", "C3", "C4", "C5", "C7", "C8", "C9", "C10", "C11", "C12", "C13", "C14", "C15"]
SETTLE = {"C1": "a spectrum taken during the flare", "C2": "Gaia flare transits over a wider scan-angle range",
          "C3": "denser multi-band photometry around peak", "C4": "a spectroscopic host redshift",
          "C7": "a longer quiet baseline", "C8": "BP/RP colours at S/N>3 over >15 d",
          "C9": "host AGN diagnostics (WISE colours, emission-line ratios)",
          "C10": "a sharper host nucleus position (HST/Legacy Survey) or a 2-D C2 shift",
          "C11": "Pan-STARRS epochs during the flare", "C12": "an ASAS-SN forced light curve at the position",
          "C13": "NEOWISE visits before the flare and 0.5-3 yr after peak", "C14": "deeper X-ray coverage (eRASS1 / pointed)",
          "C15": "a spectrum taken during the flare"}


def overall(o):
    get = lambda c: o.get(c, {}).get("outcome", "UNAVAILABLE")
    pre = ""
    if get("C1") == "REVIEW":
        pre = "SPECTRUM DURING FLARE FOUND (spectroscopic confirmation needs a human to see SN features in it); "
    sup = [c for c in CHECKS if get(c) == "PASS"]
    against = [c for c in CHECKS if get(c) == "FAIL"]
    flags = []
    if get("C9") == "FAIL": flags.append("C9 host AGN")
    if o.get("C14", {}).get("agn_flag"): flags.append("C14 X-ray")
    if get("C13") == "FAIL": flags.append("C13 mid-IR echo")
    if against:
        v = "evidence against a normal SN: " + "; ".join(f"{c} FAIL ({o[c].get('note', '')[:90]})" for c in against)
    elif (get("C2") == "PASS" or get("C10") == "PASS") and get("C3") == "PASS" and get("C7") == "PASS" and not flags:
        v = "strong photometric SN"
    else:
        # only what stands between this object and "strong photometric SN" (plus a classification spectrum)
        need = []
        if get("C2") != "PASS" and get("C10") != "PASS":
            need.append(f"C2/C10 off-nuclear position: {SETTLE['C2']}, or {SETTLE['C10']}")
        need += [f"{c}: {SETTLE[c]}" for c in ("C3", "C7") if get(c) != "PASS"]
        if flags: need.append("resolve the AGN/echo flag(s) " + ", ".join(flags) + f" ({SETTLE['C9']}; {SETTLE['C14']})")
        need.append("human classification of the C1 flare spectrum" if get("C1") == "REVIEW" else f"C1: {SETTLE['C1']}")
        v = "SN-consistent, insufficient data (would settle it: " + "; ".join(need) + ")"
    return pre + v + f" | PASS: {','.join(sup) or '-'} | FAIL: {','.join(against) or '-'}"


def run_object(T, atl):
    ctx, out = {}, {}
    T["tag"] = T["tns_name"].replace(" ", "")
    log("=====", T["tns_name"], T["source_id"])
    try:
        lc, host, hsc = gaia_lc(T); ctx["lc"] = lc
        lc.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_gaia.csv"), index=False)
        w = lc[(lc.band == "g") & (lc.mjd >= T["mjd_nondet"]) & (lc.mjd <= T["mjd_peak"] + 200)]
        if len(w) and w.dflux.max() > 0:
            ctx["m_peak_G"] = float(-2.5 * np.log10(w.dflux.max()) + ZP["g"])
        log("   gaia lc", len(lc), "points; host G", round(host["g"], 1), "peak G", ctx.get("m_peak_G"))
    except Exception as e:
        log("   gaia lc UNAVAILABLE", type(e).__name__, str(e)[:200])
    try:
        alc, note = atlas_lc(T, atl); ctx["atlas"] = alc
        if alc is not None: alc.to_csv(os.path.join(OUT, "lc", f"{T['tag']}_atlas.csv"), index=False)
        log("   atlas:", "none" if alc is None else len(alc), note)
    except Exception as e:
        log("   atlas failed", e)
    if pd.notna(T.get("z")): ctx["hostz"] = (float(T["z"]), str(T.get("zsrc")))
    try: ctx["ebv"] = mw_ebv(T)
    except Exception as e: log("   E(B-V) unavailable", str(e)[:120])
    t0 = time.time()
    # C13 (slow IRSA TAP query, independent of everything else) runs in a background thread from the start
    import threading
    bg = {}
    def _c13():
        t = time.time()
        try: bg["r"] = c13_neowise(T, {})
        except Unavailable as e: bg["r"] = res("C13", "UNAVAILABLE", str(e)[:300])
        except Exception as e: bg["r"] = res("C13", "UNAVAILABLE", f"code error {type(e).__name__}: {str(e)[:200]}")
        bg["dt"] = time.time() - t
    th13 = threading.Thread(target=_c13, daemon=True); th13.start()
    def _join13(T_, ctx_):
        th13.join(max(20.0, BUDGET_S + 40 - (time.time() - t0)))
        if th13.is_alive(): raise Unavailable("IRSA NEOWISE query still running at the per-object time budget")
        log(f"   (C13 ran in background for {bg.get('dt', 0):.0f}s)")
        return bg["r"]
    for c, fn in (("C15", c15_spectra), ("C1", c1_spectra), ("C4", c4_redshift), ("C11", c11_ps1det), ("C3", c3_lcfit),
                  ("C2", c2_astrometry), ("C10", c10_nucleus), ("C7", c7_quiescence), ("C8", c8_colour), ("C9", c9_agn),
                  ("C5", c5_radio), ("C14", c14_xray), ("C12", c12_asassn), ("C13", _join13)):
        t = time.time()
        if c in ("C12", "C14", "C5") and t - t0 > BUDGET_S:
            out[c] = res(c, "UNAVAILABLE", f"skipped: per-object time budget ({BUDGET_S} s) used up")
            log(f"   {c} skipped (budget)"); continue
        try:
            out[c] = fn(T, ctx)
        except Unavailable as e:
            out[c] = res(c, "UNAVAILABLE", str(e)[:300])
        except Exception as e:
            traceback.print_exc()
            out[c] = res(c, "UNAVAILABLE", f"code error {type(e).__name__}: {str(e)[:200]}")
        log(f"   {c} {out[c]['outcome']} ({time.time() - t:.0f}s): {out[c]['note'][:200]}")
    # C4 ran before C3 so that a spectroscopic redshift fixes z; it used the Gaia peak only.
    return out


def write_md(summ, longrows):
    L = ["# Supernova checks for the SearchChev channel-21 Gaia DR4 archival transients", "",
         f"Run {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}.  Code: archsn/sncheck.py.  UNAVAILABLE = lookup failed "
         "(never a negative result).  C1 REVIEW = a spectrum taken during the flare was saved for a human to classify; "
         "C1 INCONCLUSIVE = no spectrum during the flare.  C5 is a note only.  C6 (UV) skipped; X-ray is C14.", "",
         "Verdict (three outcomes only; a check that is not PASS is never by itself evidence against a supernova): "
         "**strong photometric SN** = (C2 or C10 off-nuclear PASS) and C3 PASS and C7 PASS and no AGN/echo flag "
         "(C9 FAIL, C14 X-ray flag, C13 FAIL); **evidence against a normal SN** only when a check actively FAILs (named); "
         "otherwise **SN-consistent, insufficient data**, listing the data that would settle it.  "
         "Spectroscopic confirmation additionally needs a human to see SN features in a C1 REVIEW spectrum.", "",
         "## Assumptions (C2 floor, C10-C15)", "",
         f"- C2: a photocentre shift below {C2_FLOOR_MAS:.0f} mas is INCONCLUSIVE whatever its significance or error (never PASS or FAIL) (Gaia scan-angle-dependent "
         "centroiding of extended hosts); the C2 shift s is already the transient-to-quiet-photocentre offset, because the fit weights "
         "each transit by f = transient flux / total flux (photocentre shift = f s), i.e. it is the shift scaled by total/transient flux.",
         "- C10 nucleus: nearest Pan-STARRS DR2 mean-table object within 3\" with PSF-Kron > 0.05 mag (i band, else r); if none is "
         "extended the nearest object is used and C10 is INCONCLUSIVE.  Transient position = Gaia DR4 mean position (gaiadr4.gaia_source) "
         "+ quiet-photocentre offset (dA, dD) + s from the C2 fit, taking the epoch AL values as residuals about the DR4 source solution "
         "(if their median |AL| exceeds 1\" the code instead uses (1 - mean f) s).  Error budget per axis: Gaia ra/dec errors, the full "
         f"C2 covariance of (dA+sA, dD+sD), PS1 raMeanErr/decMeanErr, a PS1 systematic floor of {PS1_SYS:.3f}\" and a frame tie of "
         f"{FRAME_TIE:.3f}\" (PS1 DR2 is calibrated to early Gaia releases).  Galaxies have no proper motion, so the epoch difference is "
         "ignored.  Significance is the 2-D Mahalanobis distance; PASS (off-nuclear) if > 3 sigma and > 0.1\"; FAIL (nuclear) if within "
         "3 sigma of zero, offset < 0.05\" and the largest 1-sigma axis < 0.05\"; otherwise INCONCLUSIVE.  The physical offset uses the "
         "Planck18 angular-diameter distance at the C4 redshift.  Gaia and PS1 centroid extended light differently, so a host-morphology "
         "term of order tens of mas is not modelled; the PS1 mean (2009-2014 epochs) predates the flares unless C11 says otherwise.",
         "- C11: PS1 DR2 detection table of the PS1 object within 1.5\"; psfQfPerfect > 0.85; host flux = median of detections outside "
         "[non-detection - 30 d, peak + 400 d] per filter (>= 3 needed), its robust scatter added to the errors; window = "
         "[non-detection - 30, peak + 100] d, these points enter the C3 fit as ps1::grizy (AB, uJy).",
         "- C12: run only when the Gaia peak G < 18; ASAS-SN Sky Patrol v2 (pyasassn) serves light curves only for catalogued sources "
         "within 5\"; quality G only; PASS = >= 2 window epochs > 5 sigma above the baseline median with < 5% baseline outliers; FAIL = "
         ">= 10% baseline outliers.",
         "- C13: NEOWISE-R single exposures (IRSA neowiser_p1bs_psd, 3\") with qual_frame > 0, qi_fact > 0, saa_sep > 0, moon_masked 00, "
         "nb <= 1, na = 0, cc_flags 0 in the band; visits split at 50 d gaps; baseline = pre-flare visits (else >= 2 visits > 4 yr after "
         "peak); echo window 0.5-3 yr after peak.  FAIL (strong long echo) = >= 2 visits > 5 sigma spanning >= 300 d and >= 0.3 mag "
         "brightening in W1 or W2; any > 3 sigma visit otherwise is INCONCLUSIVE.",
         "- C14: eRASS1 main (J/A+A/682/A34/erass1-m; eROSITA-DE sky only, Galactic l 180-360) and ROSAT 2RXS within 15\".  2RXS is "
         "J/A+A/588/A103 on VizieR (IX/52 is the XXL survey, not 2RXS).  A match is an AGN flag (INCONCLUSIVE, blocks 'strong'), not a FAIL.",
         "- C15: 6dFGS DR3 (VII/259/spectra) and 2dFGRS (VII/250/2dfgrs) within 3.6\"; q_z >= 3 redshifts go to C1/C4 as host redshifts; "
         "both surveys predate the Gaia-era flares, so they cannot classify the transient.", "",
         "| object | " + " | ".join(CHECKS) + " | verdict |",
         "|" + "---|" * (len(CHECKS) + 2)]
    for s in summ:
        L.append("| " + " | ".join([s["tns_name"]] + [s[c] for c in CHECKS] + [s["overall"]]) + " |")
    L += ["", "## Details", ""]
    for s in summ:
        L.append(f"### {s['tns_name']} (Gaia DR4 {s['source_id']})")
        for r in longrows:
            if r["tns_name"] == s["tns_name"]: L.append(f"- **{r['check']} {r['outcome']}**: {r['note']}")
        L.append("")
    open(os.path.join(OUT, "SUMMARY.md"), "w").write("\n".join(L) + "\n")


def main():
    global OUT, LOGF
    OUT = sys.argv[1]
    for d in ("spectra", "astrometry", "lc", "hostz"): os.makedirs(os.path.join(OUT, d), exist_ok=True)
    LOGF = open(os.path.join(OUT, "log.txt"), "a")
    args = sys.argv[2:]
    if args[:1] == ["--only"]: args = [a.strip() for a in args[1:] if a.strip()]
    names = args or NAMES
    S = pd.read_csv(os.path.join(HERE, "specz_targets.csv"), dtype={"source_id": str})
    F = pd.read_csv(os.path.join(HERE, "target_files.csv"), dtype={"source_id": str})
    Z = pd.read_csv(os.path.join(HERE, "host_z.csv"), dtype={"source_id": str})
    S = S.merge(F[["source_id", "file"]], on="source_id", how="left").merge(Z, on="source_id", how="left")
    atl = atlas_files(); log("ATLAS files:", len(atl))
    summ, longrows = [], []
    for n in names:
        x = S[S.tns_name == n]
        if x.empty: log("not in specz_targets.csv:", n); continue
        T = x.iloc[0].to_dict()
        for k in ("ra", "dec", "mjd_nondet", "mjd_disc", "mjd_peak"): T[k] = float(T[k])
        o = run_object(T, atl)
        for c in CHECKS:
            r = dict(o[c]); r.update(tns_name=n, source_id=T["source_id"]); longrows.append(r)
        s = dict(tns_name=n, source_id=T["source_id"], **{c: o[c]["outcome"] for c in CHECKS})
        s["C3_type"] = o["C3"].get("sn_type", ""); s["C2_sep_mas"] = o["C2"].get("sep_mas", "")
        s["C2_z"] = o["C2"].get("z_offset", ""); s["C4_M"] = o["C4"].get("M_peak_G", ""); s["C4_z"] = o["C4"].get("z", "")
        s["C10_off_arcsec"] = o["C10"].get("offset_arcsec", ""); s["C10_off_err"] = o["C10"].get("offset_err_arcsec", "")
        s["C10_sig"] = o["C10"].get("offset_sig", ""); s["C10_kpc"] = o["C10"].get("offset_kpc", "")
        s["C11_n_window"] = o["C11"].get("n_window", ""); s["C11_n_s5"] = o["C11"].get("n_window_s5", "")
        s["C3_n_ps1"] = o["C3"].get("n_ps1", ""); s["C12_n_s5"] = o["C12"].get("n_window_s5", "")
        s["C13_w1_sig"] = o["C13"].get("w1_max_sig", ""); s["C13_w1_dmag"] = o["C13"].get("w1_max_dmag", "")
        s["C14_agn_flag"] = o["C14"].get("agn_flag", ""); s["C15_n"] = (o["C15"].get("n_6dfgs", 0) or 0) + (o["C15"].get("n_2dfgrs", 0) or 0)
        s["overall"] = overall(o); summ.append(s)
        pd.DataFrame(longrows).to_csv(os.path.join(OUT, "checks.csv"), index=False)
        pd.DataFrame(summ).to_csv(os.path.join(OUT, "summary.csv"), index=False)
        write_md(summ, longrows)
    log("DONE", len(summ))


if __name__ == "__main__":
    main()
