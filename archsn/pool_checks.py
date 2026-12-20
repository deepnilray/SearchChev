"""Fallback chains for the pool screen (archsn/pool_screen.py).  Every function records which service answered.

gaia_cdn_neighbours : Gaia DR4 gaia_source from the bulk CDN (gaia-dr4.eu-1.cdn77-storage.com, reachable from
    GitHub runners).  Files are sorted by source_id, one row group each; archsn/gaia_dr4_source_index.csv (built from
    the parquet footers) gives each file's source_id range.  source_id >> 35 is the HEALPix level-12 nested pixel, so
    for each candidate we take the level-12 pixels touching a 62" disc, read only 10 columns of only the files that hold
    those pixels (HTTP range reads), and cache per pixel (GAIA_CACHE dir, kept between runs with actions/cache).
    Fallback: ESA Gaia TAP (gea.esac.esa.int, gaiadr4.gaia_source), small uploads with retries.
astrom_bright       : nearest DR4 source within 1" (parallax or proper motion > 5 sigma -> star) and brightest G < 13
    within 60" (artefact), plus Gaia Science Alerts (DR4 ScienceAlerts table, CDN): an alerted source within 3".
simbad_chain        : SIMBAD TAP at CDS -> SIMBAD TAP at CfA -> NED cone (3") per row.
viz_batch           : VizieR mirrors, in order (ADAC Tokyo and Cambridge first; cds/cfa/idia/iucaa failed on runners).
crts                : CRTS transient lists (nesssi.cacr.caltech.edu), within 3".
Nothing private is ever printed: logs carry counts, service names and exception types only."""
import os, io, re, time, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = os.path.dirname(os.path.abspath(__file__))
def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)
UA = {"User-Agent": "Mozilla/5.0 (SearchChev research)"}

CDN = "https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/"
GCOLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "phot_g_mean_mag"]
R_ASTROM, R_BRIGHT, R_ALERT, R_SIMBAD, R_CRTS = 1.0, 60.0, 3.0, 3.0, 3.0
G_BRIGHT, SNR_STAR = 13.0, 5.0

# runner probe 2026-12-20: CfA and IDIA answer; CDS 404, IUCAA/ADAC/Cambridge/INASAN/NAOC time out -> kept last, short timeout
VIZ_SERVERS = ["vizier.cfa.harvard.edu", "vizier.idia.ac.za", "vizier.cds.unistra.fr", "vizier.nao.ac.jp",
               "vizier.ast.cam.ac.uk", "vizier.iucaa.in", "vizier.china-vo.org", "vizier.inasan.ru"]
VIZ_LIVE = {"vizier.cfa.harvard.edu", "vizier.idia.ac.za"}
SIMBAD_TAP = [("simbad_cds", "https://simbad.cds.unistra.fr/simbad/sim-tap"),
              ("simbad_cfa", "https://simbad.cfa.harvard.edu/simbad/sim-tap"),
              ("simbad_cfa2", "https://simbad.harvard.edu/simbad/sim-tap")]
ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def chunks(df, n):
    for i in range(0, len(df), n): yield df.iloc[i:i + n]


# ------------------------------------------------------------------------------------------------ Gaia DR4 via CDN
def _pixels(ra, dec, radius_arcsec):
    from astropy_healpix import HEALPix
    hp = HEALPix(nside=2 ** 12, order="nested")
    return [set(int(x) for x in hp.cone_search_lonlat(a * u.deg, d * u.deg, radius=radius_arcsec * u.arcsec))
            for a, d in zip(ra, dec)]


def _read_file(path, tries=5):
    import pyarrow.parquet as pq, fsspec
    fs = fsspec.filesystem("https", headers=UA)
    for k in range(tries):
        try:
            with fs.open(CDN + "GaiaSource/" + path, block_size=8 * 2 ** 20) as f:
                return pq.read_table(f, columns=GCOLS).to_pandas()
        except Exception as e:
            log("  gaia cdn", type(e).__name__, "try", k + 1); time.sleep(10 * (k + 1))
    raise RuntimeError("Gaia CDN read failed")


def gaia_cdn_neighbours(P, radius=R_BRIGHT + 2.0, cache=None, threads=6):
    """Gaia DR4 sources (GCOLS) in the level-12 pixels around each row: dict row -> DataFrame.  Pixels whose files
    could not be read are missing; rows touching them are returned in `failed`."""
    cache = cache or os.environ.get("GAIA_CACHE", os.path.join(os.getcwd(), "gaia_cache"))
    os.makedirs(cache, exist_ok=True)
    I = pd.read_csv(os.path.join(ROOT, "gaia_dr4_source_index.csv"))
    lo, hi = I.sid_min.values.astype(np.int64), I.sid_max.values.astype(np.int64)
    pix = _pixels(P.ra.values, P.dec.values, radius)
    need = set().union(*pix) if pix else set()
    cp = lambda q: os.path.join(cache, f"{q // 4096}", f"{q}.parquet")
    missing = sorted(q for q in need if not os.path.isfile(cp(q)))
    files = {}
    for q in missing:
        a, b = np.int64(q) << 35, ((np.int64(q) + 1) << 35) - 1
        for j in np.flatnonzero((lo <= b) & (hi >= a)): files.setdefault(int(j), []).append(q)
    log("gaia cdn: pixels", len(need), "cached", len(need) - len(missing), "files to read", len(files))
    got = {q: [] for q in missing}; bad = set()
    def work(j):
        try: return j, _read_file(I.path.values[j])
        except RuntimeError: return j, None
    t0 = time.time()
    with ThreadPoolExecutor(threads) as ex:
        for n, (j, T) in enumerate(ex.map(work, list(files))):
            if T is None: bad.update(files[j]); continue
            px = (T.source_id.values.astype(np.int64) >> 35)
            for q in files[j]: got[q].append(T[px == q])
            if n % 25 == 24: log("  gaia cdn files", n + 1, "of", len(files), f"{time.time() - t0:.0f}s")
    for q, parts in got.items():
        if q in bad: continue
        os.makedirs(os.path.dirname(cp(q)), exist_ok=True)
        (pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({c: [] for c in GCOLS})).to_parquet(cp(q))
    out, failed = {}, []
    for r, s in enumerate(pix):
        if s & bad: failed.append(r); continue
        out[r] = pd.concat([pd.read_parquet(cp(q)) for q in s], ignore_index=True)
    return out, failed


def _esa_one(ra, dec, radius, tries=4):
    q = (f"SELECT {', '.join(GCOLS)} FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {radius / 3600.0:.7f}))")
    for k in range(tries):
        try:
            r = requests.post(ESA_TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), headers=UA, timeout=(15, 120))
            if r.status_code == 200 and r.text.startswith("source_id"): return pd.read_csv(io.StringIO(r.text))
            log("  esa tap http", r.status_code)
        except requests.RequestException as e:
            log("  esa tap error", type(e).__name__)
        time.sleep(10 * (k + 1))
    return None


def esa_tap_neighbours(P, rows, radius=R_BRIGHT, threads=4):
    """Fallback: ESA Gaia TAP, one small cone per row (upload joins were too slow), all DR4 sources within `radius`."""
    out, failed = {}, []
    with ThreadPoolExecutor(threads) as ex:
        for r, T in zip(rows, ex.map(lambda r: _esa_one(P.ra.values[r], P.dec.values[r], radius), rows)):
            if T is None: failed.append(int(r))
            else: out[int(r)] = T
    return out, failed


_alerts = {}
def alert_ids():
    if "ids" not in _alerts:
        for k in range(4):
            try:
                r = requests.get(CDN + "Science_Alerts/ScienceAlerts/data/ScienceAlerts_001.parquet", headers=UA, timeout=120)
                r.raise_for_status()
                A = pd.read_parquet(io.BytesIO(r.content)); break
            except Exception as e:
                log("  gaia alerts", type(e).__name__); time.sleep(10 * (k + 1))
        else:
            raise RuntimeError("Gaia ScienceAlerts table unavailable")
        _alerts["ids"] = dict(zip(A.source_id.astype(np.int64), A.name.astype(str)))
        log("gaia science alerts", len(A))
    return _alerts["ids"]


def astrom_bright(P, rows=None):
    """Fill plx_snr, pm_snr, astrom_src, bright_g, bright_sep, bright_src, gsa_name, gsa_sep for `rows` (default all).
    Returns (rows answered, rows failed)."""
    rows = list(range(len(P))) if rows is None else list(rows)
    if not rows: return [], []
    for c, v in (("plx_snr", np.nan), ("pm_snr", np.nan), ("astrom_src", ""), ("bright_g", np.nan), ("bright_sep", np.nan),
                 ("bright_src", ""), ("gsa_name", ""), ("gsa_sep", np.nan)):
        if c not in P: P[c] = v
    Q = P.iloc[rows].reset_index(drop=True)
    try:
        nb, fl = gaia_cdn_neighbours(Q); src = {i: "gaia_cdn" for i in nb}
    except Exception as e:
        log("gaia cdn UNAVAILABLE", type(e).__name__); nb, fl, src = {}, list(range(len(Q))), {}
    if fl:
        log("gaia: ESA TAP fallback for", len(fl), "rows")
        n2, fl = esa_tap_neighbours(Q, fl); nb.update(n2); src.update({i: "esa_tap" for i in n2})
    al = alert_ids()
    for i, T in nb.items():
        r = rows[i]
        if len(T):
            s = SkyCoord(T.ra.values * u.deg, T.dec.values * u.deg).separation(SkyCoord(Q.ra.values[i] * u.deg, Q.dec.values[i] * u.deg)).arcsec
        else:
            s = np.array([])
        f = lambda c: pd.to_numeric(T[c], errors="coerce").values
        near = np.flatnonzero(s <= R_ASTROM)
        if len(near):
            k = near[np.argmin(s[near])]
            P.loc[r, "plx_snr"] = f("parallax")[k] / f("parallax_error")[k]
            P.loc[r, "pm_snr"] = np.hypot(f("pmra")[k] / f("pmra_error")[k], f("pmdec")[k] / f("pmdec_error")[k])
        else:
            P.loc[r, ["plx_snr", "pm_snr"]] = [np.nan, np.nan]
        br = np.flatnonzero((s <= R_BRIGHT) & (f("phot_g_mean_mag") < G_BRIGHT)) if len(s) else []
        if len(br):
            k = br[np.argmin(f("phot_g_mean_mag")[br])]; P.loc[r, ["bright_g", "bright_sep"]] = [f("phot_g_mean_mag")[k], s[k]]
        else:
            P.loc[r, ["bright_g", "bright_sep"]] = [np.nan, np.nan]
        own = int(Q.source_id.values[i])
        cand = [(0.0, al[own])] if own in al else []
        cand += [(s[k], al[int(x)]) for k, x in enumerate(T.source_id.values) if s[k] <= R_ALERT and int(x) in al] if len(s) else []
        P.loc[r, ["gsa_name", "gsa_sep"]] = list(min(cand)[::-1]) if cand else ["", np.nan]
        P.loc[r, ["astrom_src", "bright_src"]] = [src[i], src[i]]
    return [rows[i] for i in nb], [rows[i] for i in fl]


# ------------------------------------------------------------------------------------------------ VizieR mirrors
_good = {"srv": None}

def viz_cones(P, catalog, radius, columns, filters=None):
    """Last resort: one small asu-tsv cone per row on the live mirrors (the form that worked from runners)."""
    out, used = [], set()
    for i in range(len(P)):
        for k, srv in enumerate(sorted(VIZ_LIVE) * 3):
            try:
                prm = {"-source": catalog, "-c": f"{P.ra.values[i]:.6f} {P.dec.values[i]:+.6f}", "-c.rs": f"{radius}",
                       "-c.u": "arcsec", "-out": ",".join(columns), "-out.max": "unlimited"}
                prm.update(filters or {})
                r = requests.get(f"https://{srv}/viz-bin/asu-tsv", params=prm, headers=UA, timeout=(15, 120))
                if r.status_code != 200: raise requests.HTTPError(str(r.status_code))
                L = [l for l in r.text.splitlines() if l and not l.startswith("#")]
                if L:
                    hdr = [h.strip() for h in L[0].split("\t")]
                    rows = [[x.strip() for x in l.split("\t")] for l in L[3:] if "\t" in l]
                    if rows:
                        t = pd.DataFrame(rows, columns=hdr[:len(rows[0])])
                        for c in t.columns:
                            if c in ("RAJ2000", "DEJ2000", "RA_ICRS", "DE_ICRS", "z", "Gmag", "PGal"): t[c] = pd.to_numeric(t[c], errors="coerce")
                        t["row"] = i; out.append(t)
                used.add(srv); break
            except Exception as e:
                log("  vizier cone", srv, type(e).__name__); time.sleep(5 * (k + 1))
        else:
            raise RuntimeError(f"VizieR cones {catalog} failed")
    T = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["row"] + columns)
    if len(T):
        rc = [x for x in T.columns if x in ("RAJ2000", "RA_ICRS")][0]; dc = [x for x in T.columns if x in ("DEJ2000", "DE_ICRS")][0]
        T["_r"] = SkyCoord(T[rc].values * u.deg, T[dc].values * u.deg).separation(
            SkyCoord(P.ra.values[T.row.values] * u.deg, P.dec.values[T.row.values] * u.deg)).arcsec
        T = T[T["_r"] <= radius + 0.01]
    else:
        T["_r"] = []
    return T, "cone:" + "+".join(sorted(used))


def viz_batch(P, catalog, radius, columns, filters=None, chunk=100):
    try:
        return _viz_batch(P, catalog, radius, columns, filters, chunk)
    except RuntimeError:
        log("  vizier", catalog, "batch failed on every mirror: per-object cones")
        return viz_cones(P.reset_index(drop=True), catalog, radius, columns, filters)


def _viz_batch(P, catalog, radius, columns, filters=None, chunk=100):
    """All catalogue rows within radius of each candidate, column 'row' = position in P.  Returns (table, servers used)."""
    from astroquery.vizier import Vizier
    out, used = [], set()
    P = P.reset_index(drop=True)
    for c in chunks(P.assign(row=P.index), chunk):
        sc = SkyCoord(c.ra.values * u.deg, c.dec.values * u.deg)
        order = ([_good["srv"]] if _good["srv"] else []) + [s for s in VIZ_SERVERS if s != _good["srv"]]
        last = None
        for k, srv in enumerate(order + [x for x in order if x in VIZ_LIVE]):
            try:
                v = Vizier(vizier_server=srv, columns=["_q", "_r"] + columns, column_filters=filters or {}, row_limit=-1,
                           timeout=300 if srv in VIZ_LIVE else 20)
                tl = v.query_region(sc, radius=radius * u.arcsec, catalog=catalog)
                _good["srv"] = srv; used.add(srv)
                if len(tl):
                    t = tl[0].to_pandas()
                    t["row"] = c.row.values[t["_q"].values.astype(int) - 1] if "_q" in t else c.row.values[0]
                    rc = [x for x in t.columns if x in ("RAJ2000", "RA_ICRS")][0]; dc = [x for x in t.columns if x in ("DEJ2000", "DE_ICRS")][0]
                    t["_r"] = SkyCoord(t[rc].values * u.deg, t[dc].values * u.deg).separation(
                        SkyCoord(P.ra.values[t.row.values] * u.deg, P.dec.values[t.row.values] * u.deg)).arcsec
                    out.append(t[t["_r"] <= radius + 0.01])
                break
            except Exception as e:
                last = e; log("  vizier", catalog, srv, type(e).__name__); time.sleep(min(5 * (k + 1), 40))
        else:
            raise RuntimeError(f"VizieR {catalog}: {type(last).__name__}")
    T = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["_q", "_r", "row"] + columns)
    return T, "+".join(sorted(used))


def nearest(t, n, key="_r"):
    t = t.sort_values(key).drop_duplicates("row")
    return t.set_index("row").reindex(range(n))


# ------------------------------------------------------------------------------------------------ SIMBAD -> NED
NED_QSO = {"QSO", "Q_Lens", "QGroup", "BLLac", "Blazar", "AGN", "Sy1", "Sy2"}
NED_SN = {"SN", "Nova", "TDE"}

def ned_class(t):
    t = str(t).strip()
    if t in NED_QSO: return "qso"
    if t in NED_SN: return "sn"
    if t.endswith("*") or t in ("PN", "Psr", "WD", "CV"): return "star"
    return ""


def _simbad_alive(url):
    try:
        r = requests.get(url + "/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY="SELECT TOP 1 main_id FROM basic"),
                         headers=UA, timeout=(10, 30))
        return r.status_code == 200 and "main_id" in r.text
    except requests.RequestException:
        return False


def _simbad_tap(P, url, chunk=300, tries=2):
    out = []
    up = pd.DataFrame(dict(rid=np.arange(len(P)), ra=P.ra.values, dec=P.dec.values))
    q = f"""SELECT t.rid, b.main_id, b.otype,
        DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', t.ra, t.dec))*3600 AS simbad_sep
        FROM TAP_UPLOAD.t AS t JOIN basic AS b
        ON 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', t.ra, t.dec, {R_SIMBAD}/3600))"""
    for c in chunks(up, chunk):
        buf = io.BytesIO(); Table.from_pandas(c).write(buf, format="votable"); data = buf.getvalue()
        for k in range(tries):
            try:
                r = requests.post(url + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC="200000",
                                  UPLOAD="t,param:t"), files={"t": ("t.xml", data)}, headers=UA, timeout=(10, 180))
                if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                    out.append(pd.read_csv(io.StringIO(r.text)).rename(columns={"rid": "row"})); break
                log("  simbad http", r.status_code)
            except requests.RequestException as e:
                log("  simbad error", type(e).__name__)
            time.sleep(10 * (k + 1))
        else:
            raise RuntimeError("SIMBAD TAP failed")
    S = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["row", "main_id", "otype", "simbad_sep"])
    return nearest(S, len(P), "simbad_sep")


NED_URL = "https://ned.ipac.caltech.edu/cgi-bin/objsearch"
def _ned_one(ra, dec, tries=4):
    """Direct NED cone (the objsearch endpoint answered from runners when astroquery's did not)."""
    from astropy.io.votable import parse_single_table
    params = dict(search_type="Near Position Search", in_csys="Equatorial", in_equinox="J2000",
                  lon=f"{ra:.6f}d", lat=f"{dec:.6f}d", radius=f"{R_SIMBAD/60.0:.4f}", of="xml_main")
    for k in range(tries):
        try:
            r = requests.get(NED_URL, params=params, headers=UA, timeout=(10, 60))
            if r.status_code == 200 and b"<VOTABLE" in r.content[:4000].upper():
                if b"<TABLEDATA>" not in r.content and b"<TR>" not in r.content:
                    return "", "", np.nan
                t = parse_single_table(io.BytesIO(r.content)).to_table(use_names_over_ids=True).to_pandas()
                cols = {c.lower(): c for c in t.columns}
                nm = cols.get("object name") or cols.get("main_col2") or list(t.columns)[1]
                ty = cols.get("type") or cols.get("object type")
                se = cols.get("separation") or cols.get("distance (arcmin)")
                if ty is None or not len(t): return "", "", np.nan
                t["c"] = t[ty].astype(str).map(ned_class)
                t["pri"] = t["c"].map({"qso": 0, "sn": 1, "star": 2}).fillna(3)
                t = t.sort_values(["pri"] + ([se] if se else []))
                sep = float(t[se].iloc[0]) * 60.0 if se else np.nan
                return str(t[nm].iloc[0]), "NED:" + str(t[ty].iloc[0]).strip(), sep
            log("  ned http", r.status_code)
        except Exception as e:
            log("  ned", type(e).__name__)
        time.sleep(15 * (k + 1))
    raise RuntimeError("NED failed")


def simbad_chain(P, rows=None):
    """Fill simbad_id, simbad_otype, simbad_sep, simbad_src for rows; returns (answered, failed)."""
    rows = list(range(len(P))) if rows is None else list(rows)
    for c, v in (("simbad_id", ""), ("simbad_otype", ""), ("simbad_sep", np.nan), ("simbad_src", "")):
        if c not in P: P[c] = v
    P["simbad_id"] = P["simbad_id"].astype(object); P["simbad_otype"] = P["simbad_otype"].astype(object)
    if not rows: return [], []
    Q = P.iloc[rows].reset_index(drop=True)
    for name, url in SIMBAD_TAP:
        if not _simbad_alive(url):
            log("simbad", name, "not answering (probe)"); continue
        try:
            t = _simbad_tap(Q, url)
            P.loc[rows, "simbad_id"] = t["main_id"].fillna("").values; P.loc[rows, "simbad_otype"] = t["otype"].fillna("").values
            P.loc[rows, "simbad_sep"] = t["simbad_sep"].values; P.loc[rows, "simbad_src"] = name
            log("simbad answered by", name); return rows, []
        except RuntimeError:
            log("simbad", name, "failed")
    log("simbad unavailable, NED used for", len(rows), "rows")
    ok, bad, fails = [], [], 0
    for r in rows:
        if fails >= 40: bad.append(r); continue
        try:
            a, b, c = _ned_one(P.ra.values[r], P.dec.values[r]); fails = 0
            P.loc[r, ["simbad_id", "simbad_otype", "simbad_sep", "simbad_src"]] = [a, b, c, "ned"]; ok.append(r)
        except RuntimeError:
            fails += 1; bad.append(r); time.sleep(60)
        time.sleep(2.0)   # throttle: NED limits fast clients
    return ok, bad


# ------------------------------------------------------------------------------------------------ CRTS
CRTS_URLS = ["http://nesssi.cacr.caltech.edu/catalina/AllSN.arch.html", "http://nesssi.cacr.caltech.edu/catalina/Allns.arch.html"]
_crts = {}
def crts_table():
    if "t" not in _crts:
        rx = re.compile(r">\s*((?:CSS|MLS|SSS)\d{6}:\d{6}[+-]\d{6})\s*</a>\s*</td>\s*<td[^>]*>\s*([\d.]+)\s*</td>\s*<td[^>]*>\s*([-+\d.]+)\s*</td>", re.I)
        rows = []
        for url in CRTS_URLS:
            for k in range(4):
                try:
                    r = requests.get(url, headers=UA, timeout=120); r.raise_for_status()
                    rows += rx.findall(r.text); break
                except requests.RequestException as e:
                    log("  crts", type(e).__name__); time.sleep(10 * (k + 1))
            else:
                raise RuntimeError("CRTS unavailable")
        t = pd.DataFrame(rows, columns=["name", "ra", "dec"]).astype({"ra": float, "dec": float}).drop_duplicates("name")
        if len(t) < 1000: raise RuntimeError("CRTS list implausibly small")
        _crts["t"] = t; log("crts transients", len(t))
    return _crts["t"]


def crts_match(P, rows=None):
    rows = list(range(len(P))) if rows is None else list(rows)
    for c, v in (("crts_name", ""), ("crts_sep", np.nan)):
        if c not in P: P[c] = v
    if not rows: return
    T = crts_table(); Q = P.iloc[rows]
    j, s, _ = SkyCoord(Q.ra.values * u.deg, Q.dec.values * u.deg).match_to_catalog_sky(SkyCoord(T.ra.values * u.deg, T.dec.values * u.deg))
    s = s.arcsec; ok = s <= R_CRTS
    P.loc[rows, "crts_name"] = np.where(ok, T.name.values[j], ""); P.loc[rows, "crts_sep"] = np.where(ok, s, np.nan)
