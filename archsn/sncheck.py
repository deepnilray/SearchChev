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
    two_d = dpsi >= 30 and smaj < 10 * max(smin, 1e-9)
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
        cols = {"gaia::g": "g", "gaia::gbp": "b", "gaia::grp": "r", "atlasc": "c", "atlaso": "orange"}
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
def _viz(**kw):
    """Vizier object bound to the first mirror that answers (the main CDS server returned 404 on runners)."""
    from astroquery.vizier import Vizier
    for srv in VIZ_SERVERS:
        try:
            v = Vizier(vizier_server=srv, **kw)
            v.get_catalogs("I/239/hip_main")   # tiny probe
            return v
        except Exception:
            continue
    raise Unavailable("VizieR: no mirror reachable")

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
            last = e; time.sleep(10 * (k + 1))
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
    u = str(unit or "arcmin")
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
            _catok[cat] = f"{type(e).__name__}: {str(e)[:100]}"
    if _catok[cat] is not True: raise Unavailable(f"{cat}: catalogue not reachable ({_catok[cat]})")
    last = None
    for k in range(3):
        try:
            tl = _viz(columns=list(columns), row_limit=-1, timeout=180).query_region(
                SkyCoord(T["ra"], T["dec"], unit="deg"), radius=radius_arcsec * u.arcsec, catalog=cat)
            return tl[0] if len(tl) else None
        except Exception as e:
            last = e; time.sleep(5 * (k + 1))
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


# ------------------------------------------------------------------------------------------------ driver
CHECKS = ["C1", "C2", "C3", "C4", "C5", "C7", "C8", "C9"]


def overall(o):
    get = lambda c: o.get(c, {}).get("outcome", "UNAVAILABLE")
    parts = []
    if get("C1") == "REVIEW":
        parts.append("SPECTRUM DURING FLARE FOUND: spectroscopically confirmed only if a human sees SN features in it")
    if get("C2") == "PASS" and get("C3") == "PASS" and get("C4") != "FAIL":
        parts.append("strong photometric SN")
    sup = [c for c in CHECKS if get(c) == "PASS"]
    against = [c for c in CHECKS if get(c) == "FAIL"]
    if not parts: parts.append("not confirmed")
    s = "; ".join(parts) + f" | PASS: {','.join(sup) or '-'} | FAIL: {','.join(against) or '-'}"
    if get("C9") == "FAIL" or get("C7") == "FAIL": s += " | AGN/variability caution"
    return s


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
    for c, fn in (("C1", c1_spectra), ("C4", c4_redshift), ("C3", c3_lcfit), ("C2", c2_astrometry),
                  ("C5", c5_radio), ("C7", c7_quiescence), ("C8", c8_colour), ("C9", c9_agn)):
        t = time.time()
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
         "C1 INCONCLUSIVE = no spectrum during the flare.  C5 is a note only.  C6 (X-ray/UV) skipped by design.", "",
         "Overall rules: 'spectroscopically confirmed' only after a human finds SN features in a C1 REVIEW spectrum; "
         "'strong photometric SN' if C2 PASS and C3 PASS and C4 not FAIL.", "",
         "| object | C1 spectra | C2 astrometry | C3 LC fit | C4 M_peak | C5 radio | C7 quiescence | C8 colour | C9 host AGN | overall |",
         "|---|---|---|---|---|---|---|---|---|---|"]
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
        s["overall"] = overall(o); summ.append(s)
        pd.DataFrame(longrows).to_csv(os.path.join(OUT, "checks.csv"), index=False)
        pd.DataFrame(summ).to_csv(os.path.join(OUT, "summary.csv"), index=False)
        write_md(summ, longrows)
    log("DONE", len(summ))


if __name__ == "__main__":
    main()
