"""Prior-art sources. Every source is a function  fn(stars) -> {source_id: {"status","error","hits","raw"}}  where
stars is a list of dicts with source_id (int), ra, dec, period_d. A source that cannot answer after its retries returns
status "ERROR" for the affected stars (the verdict then cannot be NEW). Hits follow priorart/verdict.py.

Reused from the repository: the curated VizieR list and mirrors (prior_art.py, curated_check.py), the Gaia / SIMBAD /
ALeRCE / full-VizieR-index logic (exhaustive_check.py), the ZVAR API call (zvar/zvar_check.py), the VSX live API
(uc_vetting/vet_cat.py), the SCoPe reader (scopecheck/idx.py) and the van Roestel list (data_vanroestel_ewd.csv)."""
import glob
import io
import json
import os
import re
import threading
import urllib.parse
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from common import (all_floats, extract_periods, generic_period_columns, http, parse_vizier_tsv, sep_arcsec,
                    to_float, value_to_days, vizier_response_ok)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MIRRORS = ["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "https://vizier.idia.ac.za/viz-bin/asu-tsv"]
INDEX_MIRRORS = ["https://vizier.idia.ac.za/viz-bin/VizieR-4", "https://vizier.cfa.harvard.edu/viz-bin/VizieR-4"]
ARI = "https://gaia.ari.uni-heidelberg.de/tap"
ESA = "https://gea.esac.esa.int/tap-server/tap"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
ZVAR_API = "https://api.zvar.caltech.edu"
SNAD_URL = "https://snad.space/catalog/snad_catalog.csv"
SCOPE_DIR = os.environ.get("SCOPE_DIR", os.path.join(HERE, "_scope"))
SCOPE_BUNDLES = ["01_00", "02_01", "03_02", "04_03", "05_04", "06_05", "07_06", "08_07", "09_08", "10_09", "11_10", "12_11",
                 "13_12", "14_13", "15_14", "16_15", "17_16", "18_17", "19_18", "20_19", "21_20", "22_21", "23_22", "24_23"]
CONE_ARCSEC = 10.0                             # every position match except VSX (12 Dec 2026; was 5)
VSX_ARCSEC = 5.0                               # VSX (live API and VizieR copy)
_VIZ_SEM = threading.BoundedSemaphore(6)       # at most 6 simultaneous requests to the VizieR mirrors


def H(name, periods=(), sep=None, needs_match=False, note="", unparsed=False):
    return dict(name=str(name), periods=[float(p) for p in periods], sep=None if sep is None else round(float(sep), 2),
                needs_match=bool(needs_match), note=str(note), period_unparsed=bool(unparsed))


def R(hits=None, raw=None, error=None):
    return dict(status="ERROR" if error else "OK", error=error or "", hits=hits or [], raw=raw)


def all_error(stars, msg):
    return {s["source_id"]: R(error=msg[:300]) for s in stars}


def per_star(fn, workers=6):
    """Turn fn(star) -> (hits, raw) into a source function; an exception becomes ERROR for that star."""
    def run(stars):
        def one(s):
            try:
                hits, raw = fn(s)
                return s["source_id"], R(hits, raw)
            except Exception as e:
                return s["source_id"], R(error=f"{type(e).__name__}: {e}")
        with ThreadPoolExecutor(workers) as ex:
            return dict(ex.map(one, stars))
    return run


# ============================================================ VizieR cones (curated lists)
# key: (VizieR id, [(period column, kind)], description, flag_only)
P = lambda *c: [(x, "period") for x in c]
CURATED = {
    "VSX_vizier": ("B/vsx/vsx", P("Period"), "AAVSO VSX, VizieR copy (the live API is a separate source)", False),
    "ZTF_Chen2020": ("J/ApJS/249/18/table2", P("Per", "Per-g", "Per-r"), "Chen+2020 ZTF periodic variables", False),
    "ZTF_Chen2020_susp": ("J/ApJS/249/18/table3", P("Per-g", "Per-r"), "Chen+2020 ZTF suspected variables", False),
    "ASASSN": ("II/366/catv2021", P("Per"), "ASAS-SN variable stars (catalogue v2021)", False),
    "ASASSN_I": ("J/MNRAS/477/3145", P("Per"), "ASAS-SN variable stars I (Jayasinghe+2018)", False),
    "ATLAS_Heinze2018": ("J/AJ/156/241/table4", P("fp-lngfitper", "fp-period", "ls-Pday"), "ATLAS variable stars (Heinze+2018)", False),
    "GaiaDR3_class": ("I/358/vclassre", [], "Gaia DR3 variability classifier results (VizieR)", True),
    "GaiaDR3_rot": ("I/358/vrm", P("Prot"), "Gaia DR3 rotation modulation (VizieR)", False),
    "GaiaDR3_EB": ("I/358/veb", [("Freq", "freq")], "Gaia DR3 eclipsing binaries (VizieR)", False),
    "GaiaDR2_LAV_Mowlavi2021": ("J/A+A/648/A44", [], "Gaia DR2 large-amplitude variables (Mowlavi+2021), flag-only list", True),
    "WISE_Chen2018": ("J/ApJS/237/28", P("Per"), "WISE periodic variables (Chen+2018)", False),
    "CRTS_Drake2014": ("J/ApJS/213/9", P("Per"), "CRTS periodic variables (Drake+2014)", False),
    "CRTS_Drake2013": ("J/ApJ/763/32", P("Per"), "CRTS RR Lyrae / periodic (Drake+2013)", False),
    "CRTS_Drake2017": ("J/MNRAS/469/3688", P("Per"), "CRTS periodic variables (Drake+2017)", False),
    "TESS_EB_Prsa": ("J/ApJS/258/16/tess-ebs", P("Per"), "TESS eclipsing binaries sectors 1-26 (Prsa+2022)", False),
    "TESS10k_EB": ("J/ApJS/279/50/table3", P("Per"), "TESS 10k eclipsing binaries, vetted", False),
    "TESS10k_unvetted": ("J/ApJS/279/50/table2", [], "TESS 10k eclipsing binaries, unvetted list (flag-only)", True),
    "TESS_Kounkel2022": ("J/AJ/164/137", P("Per"), "TESS rotation periods of young stars (Kounkel+2022)", False),
    "TESS_Fetherolf2023": ("J/ApJS/268/4", P("Pvar"), "TESS variability, sectors 1-26 (Fetherolf+2023)", False),
    "TESS_Skarka2022": ("J/A+A/666/A142", [("f", "freq")], "TESS variable stars in the northern ecliptic hemisphere (Skarka+2022)", False),
    "TESS_CantoMartins2020": ("J/ApJS/250/20", P("Porb1", "Porb2", "Porb3", "Prot"), "TESS rotation / orbital periods (Canto Martins+2020)", False),
    "ZTF_ML_Arevalo2026": ("J/A+A/705/A247", [], "ZTF machine-learning classes (Arevalo+2026), flag-only list", True),
    "YSO_Delfini2025": ("J/A+A/699/A145", [], "Young stellar objects (Delfini+2025), flag-only list", True),
    "Kepler_EB_Prsa2011": ("J/AJ/141/83", P("Per"), "Kepler eclipsing binaries (Prsa+2011, KEBC)", False),
    "Kepler_rot_McQuillan2014": ("J/ApJS/211/24", P("Prot"), "Kepler rotation periods (McQuillan+2014)", False),
    "Kepler_rot_Santos2021": ("J/ApJS/255/17", P("Prot"), "Kepler rotation periods (Santos+2021)", False),
    "K2_Armstrong2016": ("J/A+A/579/A19", P("Per"), "K2 variable stars (Armstrong+2016)", False),
    "NSVS_Hoffman2009": ("J/AJ/138/466", P("Per"), "NSVS variables, automated classification (Hoffman+2009)", False),
    "SuperWASP_Thiemann2021": ("J/MNRAS/502/1299", P("Periodd"), "SuperWASP variable stars (Thiemann+2021)", False),
    "SuperWASP_RRL_Greer2017": ("J/A+A/607/A11", P("Ppulse"), "SuperWASP RR Lyrae (Greer+2017)", False),
    "ASAS3": ("II/264/asas3", P("Per"), "ASAS catalogue of variable stars (Pojmanski)", False),
    "KELT_Oelkers2018": ("J/AJ/155/39", P("Per-LS"), "KELT variable stars (Oelkers+2018)", False),
    "RitterKolb": ("B/cb/cbdata", P("Orb.Per"), "Ritter and Kolb catalogue of cataclysmic binaries, LMXBs and related objects", False),
}

_VR = None
_VR_LOCK = threading.Lock()


def vizier_cone(src, ra, dec, r_arcsec, out_max=50):
    """Query CfA then IDIA; return the list of parsed tables. A hit on either mirror counts; raises only if neither
    mirror answered cleanly (same rule as prior_art.cone)."""
    answered, last = 0, None
    found = []
    for url in MIRRORS:
        try:
            with _VIZ_SEM:
                x = http("GET", url, tries=3, backoff=3, timeout=90, params={
                    "-source": src, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": r_arcsec, "-out.max": out_max, "-out.add": "_r", "-out.all": ""})
            if not vizier_response_ok(x.text):
                raise RuntimeError("VizieR error page: " + re.sub(r"\s+", " ", x.text[-160:]))
            tabs = parse_vizier_tsv(x.text)
            answered += 1
            rows = [t for t in tabs if t["rows"]]
            if rows:
                found = rows
                break
        except Exception as e:
            last = e
    if not answered:
        raise RuntimeError(f"no VizieR mirror answered for {src}: {last}")
    return found


def hits_from_tables(tables, r_arcsec, pcols=None, generic=False):
    """Every row within r_arcsec becomes a hit. pcols: fixed period columns; generic=True: recognise by name and unit."""
    hits = []
    for t in tables:
        cols = t["columns"]
        use = pcols if pcols is not None else (generic_period_columns(cols, t["units"]) if generic else [])
        name_col = next((c for c in cols if not c.startswith("_") and c not in ("recno",)), cols[0])
        for row in t["rows"]:
            try:
                sep = float(row.get("_r", ""))
            except ValueError:
                sep = None
            if sep is not None and sep > r_arcsec + 0.01:
                continue
            periods, unparsed, note = extract_periods(t, row, use)
            hits.append(H(row.get(name_col, "").strip() or "?", periods, sep, False, note, unparsed))
    return hits


def make_vizier_source(key):
    cid, pcols, desc, flag_only = CURATED[key]

    def fn(s):
        r = VSX_ARCSEC if key == "VSX_vizier" else CONE_ARCSEC
        tabs = vizier_cone(cid, s["ra"], s["dec"], r)
        return hits_from_tables(tabs, r, pcols), dict(vizier_id=cid, tables=tabs)
    return per_star(fn, workers=8)


# ============================================================ full VizieR index with variability-keyword title screen
KEY = re.compile(r"variab|period|eclips|binar|rotat|pulsat|flare|light.?curve|RR ?Lyr|Cepheid|Scuti|W ?UMa|contact|"
                 r"spot|transient|AGN|quasar|YSO|young stell|dipper|ZTF|TESS|Kepler|K2|WISE.*var|NSVS|ASAS|CRTS|Catalina|"
                 r"ATLAS|OGLE|SuperWASP|WASP|HAT|KELT|PTF|ellipsoid|time.?serie|multi.?epoch", re.I)
KEY_EXCL = re.compile(r"Input Catalog|TIC v|Gaia DR\d Part 1|photometric calibration", re.I)


def vizier_index(ra, dec, r_arcsec=CONE_ARCSEC):
    """{catalogue: title} of every VizieR table with an entry within r. Both mirrors are tried; raises if none answered."""
    last = None
    for url in INDEX_MIRRORS:
        try:
            with _VIZ_SEM:
                x = http("GET", url, tries=2, backoff=5, timeout=400, params={"-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": r_arcsec, "-out.max": 1})
            if "VizieR" in x.text and "DBMS Error" not in x.text and "not currently reachable" not in x.text and "-source=" in x.text:
                cats = {}
                for c, t in re.findall(r"VizieR\?-source=([^'\"&]+)'>([^<]+)</a>", x.text):
                    cats.setdefault(urllib.parse.unquote(c), t.strip())
                return cats
            last = RuntimeError("index page without catalogue links")
        except Exception as e:
            last = e
    raise RuntimeError(f"VizieR index unavailable: {last}")


def vizier_all_fn(s):
    cats = vizier_index(s["ra"], s["dec"])
    covered = {v[0] for v in CURATED.values()}
    hits, fetched = [], {}
    for cid, title in cats.items():
        if not KEY.search(title) or KEY_EXCL.search(title):
            continue
        if any(cid == c or cid.startswith(c + "/") or c.startswith(cid + "/") for c in covered):
            continue                     # already read in detail by a curated source
        tabs = vizier_cone(cid, s["ra"], s["dec"], CONE_ARCSEC)
        fetched[cid] = tabs
        hh = hits_from_tables(tabs, CONE_ARCSEC, generic=True)
        for h in hh:
            h["name"] = f"{cid} [{title[:70]}] {h['name']}"
        hits += hh or [H(f"{cid} [{title[:70]}] (no row within {CONE_ARCSEC:.0f} arcsec on the table query)")]
    return hits, dict(n_catalogues=len(cats), catalogues=cats, fetched=fetched)


# ============================================================ VSX live API
def vsx_fn(s):
    r = http("GET", "https://vsx.aavso.org/index.php", tries=4, timeout=90,
             params=dict(view="api.list", ra=s["ra"], dec=s["dec"], radius=30 / 3600, format="json"))
    j = r.json()
    objs = j.get("VSXObjects", {})
    objs = objs.get("VSXObject", []) if isinstance(objs, dict) else (objs or [])
    if isinstance(objs, dict):
        objs = [objs]
    hits = []
    for o in objs:
        try:
            sep = sep_arcsec(s["ra"], s["dec"], float(o.get("RA2000")), float(o.get("Declination2000")))
        except (TypeError, ValueError):
            sep = None
        per = to_float(o.get("Period"))
        hits.append(H(f"{o.get('Name')} [{o.get('VariabilityType')}]", [per] if per and per > 0 else [], sep,
                      needs_match=(sep is None or sep > VSX_ARCSEC), note="VSX entry beyond 5 arcsec counts only if the period matches"))
    return hits, j


# ============================================================ SIMBAD
SIMBAD_VAR_OTYPE = re.compile(r"V\*|^Ro|EB|RR|dS|LP|Pu|Va|Fl|^\*\*|Er|bL|WU|AL|Ce|C\*|YS|Or|TT")
SIMBAD_VAR_IDS = re.compile(r"V\* |ZTFJ|ZTF ?J|ASASSN|ATO J|NSVS|CSS_|WISE J.*var|TIC .*EB|KIC|EPIC|Gaia DR\d+ ?VARI")


def simbad_fn(s):
    q = (f"SELECT b.main_id, b.otype, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{s['ra']},{s['dec']}))*3600 AS sep, i.ids "
         f"FROM basic AS b JOIN ids AS i ON i.oidref=b.oid WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),"
         f"CIRCLE('ICRS',{s['ra']},{s['dec']},{CONE_ARCSEC / 3600}))=1")
    x = http("GET", SIMBAD, tries=4, timeout=90, params=dict(request="doQuery", lang="adql", format="json", query=q))
    j = x.json()
    names = [c["name"] for c in j["metadata"]]
    rows = [dict(zip(names, r)) for r in j["data"]]
    hits = []
    for o in rows:
        if SIMBAD_VAR_OTYPE.search(str(o.get("otype", ""))) or SIMBAD_VAR_IDS.search(str(o.get("ids", ""))):
            hits.append(H(f"{o['main_id']} otype={o['otype']}", [], o["sep"], note="SIMBAD variable-type or variable-survey identifier; SIMBAD gives no period here"))
    return hits, rows


# ============================================================ ALeRCE
ALERCE_PERIODIC = {"LPV", "E", "DSCT", "RRL", "CEP", "Periodic-Other"}


def alerce_fn(s):
    a = http("GET", "https://api.alerce.online/ztf/v1/objects/", tries=4, timeout=90, params=dict(ra=s["ra"], dec=s["dec"], radius=CONE_ARCSEC))
    hits, raw = [], []
    for it in a.json().get("items", []):
        oid = it["oid"]
        p = http("GET", f"https://api.alerce.online/ztf/v1/objects/{oid}/probabilities", tries=4, timeout=90).json()
        top = [q for q in p if q.get("classifier_name") == "lc_classifier" and q.get("ranking") == 1]
        f = http("GET", f"https://api.alerce.online/ztf/v1/objects/{oid}/features", tries=4, timeout=120).json()
        per = sorted({round(x["value"], 8) for x in f if x.get("name") in ("Multiband_period", "Period_band")
                      and x.get("value") and str(x.get("version", "")).startswith("lc_classifier")})
        periodic = [q for q in top if q["class_name"] in ALERCE_PERIODIC and q["probability"] >= 0.5]
        desc = ",".join(f"{q['class_name']}({q['probability']:.2f})" for q in top)
        raw.append(dict(oid=oid, ndet=it.get("ndet"), top=top, periods=per))
        if periodic:
            hits.append(H(f"{oid} class={desc}", per, None, note="ALeRCE periodic class p>=0.5; periods are ALeRCE Multiband_period / Period_band"))
        elif it.get("class") or any(q["class_name"] not in ("Periodic-Other",) and q["probability"] >= 0.8 for q in top):
            hits.append(H(f"{oid} class={desc}", [], None, note="ALeRCE non-periodic class (flag only)"))
    return hits, raw


# ============================================================ local lists
def vanroestel_fn(s):
    global _VR
    with _VR_LOCK:
        if _VR is None:
            _VR = pd.read_csv(os.path.join(ROOT, "data_vanroestel_ewd.csv"))
    hits = []
    for r in _VR.itertuples():
        if abs(r.dec - s["dec"]) > 0.01:
            continue
        sep = sep_arcsec(s["ra"], s["dec"], r.ra, r.dec)
        if sep <= CONE_ARCSEC:
            hits.append(H(r.ztfname, [r.period], sep))
    return hits, None


_SNAD = None


def snad_source(stars):
    global _SNAD
    try:
        if _SNAD is None:
            _SNAD = pd.read_csv(io.StringIO(http("GET", SNAD_URL, tries=4, timeout=90).text))
    except Exception as e:
        return all_error(stars, f"{type(e).__name__}: {e}")
    ra, dec = _SNAD["R.A."], _SNAD["Dec."]
    out = {}
    for s in stars:
        hits = []
        for i in _SNAD.index[(dec - s["dec"]).abs() < 0.01]:
            sep = sep_arcsec(s["ra"], s["dec"], ra[i], dec[i])
            if sep <= CONE_ARCSEC:
                hits.append(H(f"{_SNAD.Name[i]} [{_SNAD.Type[i]}]", [], sep, note="SNAD catalogue entry (flag only)"))
        out[s["source_id"]] = R(hits, None)
    return out


# ============================================================ Gaia (DR3 on ESA, DR4 on ARI)
_TAP_LOCK = threading.Lock()
_TAP_CACHE = {}
SKIP_TABLES = {"vari_spurious_signals", "vari_classifier_definition", "vari_classifier_class_definition", "vari_epoch_flags",
               "vari_epoch_radial_velocity", "vari_planetary_transit_13june2022"}
COL_EXCL = re.compile(r"error|ampl|phase|harmonic|power|fap|sde|lk_|^num_|_flag|consistency|rad_vel", re.I)


def tap(url, query, tries=4, timeout=600):
    """ADQL sync query -> DataFrame of strings. A Gaia DR4 query on ARI that fails is repeated on the ESA archive
    (same gaiadr4 schema). Raises after retries or on an error VOTable."""
    if url != ARI:
        return _tap1(url, query, tries, timeout)
    try:
        return _tap1(ARI, query, min(tries, 2), timeout)
    except Exception as e:
        print(f"  ARI TAP failed ({str(e)[:80]}); repeating on ESA", flush=True)
        return _tap1(ESA, query, tries, 900)


def _tap1(url, query, tries=4, timeout=600):
    last = None
    for k in range(tries):
        try:
            r = requests.post(url + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                              timeout=timeout, headers={"User-Agent": "searchchev-priorart/1.0"})
            if r.status_code == 200 and not r.text.lstrip().startswith("<?xml"):
                return pd.read_csv(io.StringIO(r.text), dtype=str, keep_default_na=False)
            last = RuntimeError(f"TAP {r.status_code}: {re.sub(chr(10), ' ', r.text[:200])}")
        except Exception as e:
            last = e
        time.sleep(5 * (k + 1))
    raise last


def tap_async(url, query, max_wait=3300, tries=3, poll=10):
    """UWS asynchronous ADQL query -> DataFrame of strings. Used for the big Gaia DR4 tables on ARI, where a synchronous
    query is cut at 300 s. A job that errors or is aborted is resubmitted (up to `tries`); waiting for the queue is
    bounded by max_wait seconds per attempt."""
    last = None
    for k in range(tries):
        try:
            r = requests.post(url + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=query),
                              timeout=120, allow_redirects=False, headers={"User-Agent": "searchchev-priorart/1.0"})
            job = r.headers.get("Location") or ""
            if not job:
                raise RuntimeError(f"async submit failed: HTTP {r.status_code} {r.text[:150]}")
            t0 = time.time()
            while True:
                ph = requests.get(job + "/phase", timeout=60, headers={"User-Agent": "searchchev-priorart/1.0"}).text.strip()
                if ph == "COMPLETED":
                    x = requests.get(job + "/results/result", timeout=600, headers={"User-Agent": "searchchev-priorart/1.0"})
                    if x.status_code == 200 and not x.text.lstrip().startswith("<?xml"):
                        return pd.read_csv(io.StringIO(x.text), dtype=str, keep_default_na=False)
                    raise RuntimeError(f"async result HTTP {x.status_code}: {x.text[:150]}")
                if ph in ("ERROR", "ABORTED"):
                    err = requests.get(job + "/error", timeout=60).text[:200] if ph == "ERROR" else "aborted"
                    raise RuntimeError(f"async job {ph}: {re.sub(chr(10), ' ', err)}")
                if time.time() - t0 > max_wait:
                    try:
                        requests.post(job + "/phase", data=dict(PHASE="ABORT"), timeout=30)
                    except Exception:
                        pass
                    raise RuntimeError(f"async job still {ph} after {max_wait}s")
                time.sleep(poll)
        except Exception as e:
            last = e
            time.sleep(10 * (k + 1))
    raise last


def vari_period_columns(url, schema):
    """{table: [(column, kind)]} for every <schema>.vari_* table with a period or frequency column, discovered from
    TAP_SCHEMA (so a table or column added by the archive is picked up without code changes)."""
    key = (url, schema)
    with _TAP_LOCK:
        if key in _TAP_CACHE:
            return _TAP_CACHE[key]
    d = tap(url, f"SELECT table_name, column_name, unit FROM TAP_SCHEMA.columns WHERE table_name LIKE '{schema}.vari%'")
    out, have_id = {}, set()
    for r in d.itertuples():
        t = r.table_name.split(".")[-1]
        if t in SKIP_TABLES:
            continue
        if r.column_name == "source_id":
            have_id.add(t)
        nu = re.sub(r"[\s\[\]]", "", r.unit).lower()
        c = r.column_name
        if COL_EXCL.search(c):
            continue
        if nu == "d" and re.search(r"period", c):
            out.setdefault(t, []).append((c, "period"))
        elif nu in ("1/d", "d**-1", "d-1") and re.search(r"freq", c):
            out.setdefault(t, []).append((c, "freq"))
    res = {t: v for t, v in out.items() if t in have_id}
    if not res:
        raise RuntimeError(f"no vari period columns found in {url} {schema}")
    with _TAP_LOCK:
        _TAP_CACHE[key] = res
    return res


def tapq(url, query, bulk=None):
    """Data queries. ESA: synchronous. ARI (Gaia DR4): synchronous with one attempt (anonymous async jobs stay QUEUED and
    the three biggest vari tables time out at the server's 300 s limit); if that fails and `bulk` = (table, columns, ids)
    is given, the same rows are read from the DR4 bulk-download repository."""
    if url != ARI:
        return tap(url, query)
    try:
        return tap(url, query, tries=2, timeout=290)
    except Exception as e:
        if bulk is None:
            raise
        print(f"  ARI query failed ({str(e)[:80]}); reading {bulk[0]} from the bulk repository", flush=True)
        return bulk_lookup(*bulk)


BULK_ROOT = "https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/Variability/"
_BULK = {}


def bulk_prefix(table):
    return "".join(w.capitalize() for w in table.split("_"))        # vari_classifier_feature -> VariClassifierFeature


def bulk_files(prefix):
    if prefix not in _BULK:
        txt = http("GET", f"{BULK_ROOT}{prefix}/_data_file_sizes.txt", tries=4, timeout=120).text
        _BULK[prefix] = dict(files=[l.split("\t")[0].lstrip("./") for l in txt.splitlines() if l.strip()], foot={})
    return _BULK[prefix]


def bulk_footer(prefix, i):
    import fsspec
    import pyarrow.parquet as pq
    b = bulk_files(prefix)
    if i not in b["foot"]:
        last = None
        for k in range(5):
            try:
                with fsspec.filesystem("https").open(f"{BULK_ROOT}{prefix}/{b['files'][i]}", block_size=2 ** 20) as f:
                    m = pq.ParquetFile(f).metadata
                j = m.schema.names.index("source_id")
                b["foot"][i] = [(m.row_group(r).column(j).statistics.min, m.row_group(r).column(j).statistics.max)
                                for r in range(m.num_row_groups)]
                break
            except Exception as e:
                last = e
                time.sleep(5 * (k + 1))
        else:
            raise RuntimeError(f"bulk footer {prefix} file {i}: {last}")
    return b["foot"][i]


def bulk_locate(prefix, sid):
    """(file index, row group) holding source_id sid, or None. Files are in source_id order (as for EpochPhotometry);
    the order is checked on every probe and a violation raises instead of answering 'absent'."""
    n = len(bulk_files(prefix)["files"])
    lo, hi = 0, n - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if bulk_footer(prefix, mid)[-1][1] < sid:
            lo = mid + 1
        else:
            hi = mid
    ft = bulk_footer(prefix, lo)
    if lo > 0 and bulk_footer(prefix, lo - 1)[-1][1] >= ft[0][0]:
        raise RuntimeError(f"bulk files of {prefix} are not in source_id order around file {lo}")
    for r, (a, b) in enumerate(ft):
        if a <= sid <= b:
            return lo, r
    return None


def bulk_lookup(table, columns, ids):
    """Rows of a Gaia DR4 variability table for the given DR4 source ids, from the bulk parquet files. columns: names
    wanted besides source_id. Returns a DataFrame of strings (like tap)."""
    import fsspec
    import pyarrow.parquet as pq
    prefix = bulk_prefix(table)
    loc = {}
    for sid in ids:
        x = bulk_locate(prefix, int(sid))
        if x:
            loc.setdefault(x, set()).add(int(sid))
    parts = []
    for (i, r), ss in sorted(loc.items()):
        with fsspec.filesystem("https").open(f"{BULK_ROOT}{prefix}/{bulk_files(prefix)['files'][i]}", block_size=8 * 2 ** 20) as f:
            pf = pq.ParquetFile(f)
            miss = [c for c in columns if c not in pf.schema.names]
            if miss: raise RuntimeError(f"bulk table lacks columns {miss}")   # never let a renamed period column turn into NEW
            want = ["source_id"] + list(columns)
            t = pf.read_row_group(r, columns=want).to_pandas()
        t = t[t.source_id.isin(ss)]
        parts.append(t.astype(str))
    if parts:
        return pd.concat(parts, ignore_index=True)
    return pd.DataFrame({c: [] for c in ["source_id"] + list(columns)}, dtype=str)


def id_list(ids):
    return ",".join(str(int(i)) for i in ids)


def gaia_vari_hits(url, schema, ids, id_to_star):
    """Periods in every vari_* table for the given Gaia ids. Returns {star source_id: [hits]}; a table failing raises."""
    cols = vari_period_columns(url, schema)

    def one(item):
        t, pc = item
        names = ", ".join(c for c, _ in pc)
        if schema == "gaiadr4" and t in BULK_FIRST:
            d = bulk_lookup(t, [c for c, _ in pc], ids)
        else:
            d = tapq(url, f"SELECT source_id, {names} FROM {schema}.{t} WHERE source_id IN ({id_list(ids)})",
                     bulk=(t, [c for c, _ in pc], ids) if schema == "gaiadr4" else None)
        return t, pc, d
    out = {}
    with ThreadPoolExecutor(4) as ex:
        done = list(ex.map(one, sorted(cols.items())))
    for t, pc, d in done:
        for r in d.to_dict("records"):
            periods, unparsed, notes, vals = [], False, [], []
            for c, kind in pc:
                try:
                    periods += value_to_days(r.get(c, ""), "d" if kind == "period" else "d-1", kind)
                except ValueError as e:
                    unparsed = True
                    notes.append(str(e))
                if all_floats(r.get(c, "")):
                    vals.append(f"{c}={str(r[c])[:24]}")
            sid = id_to_star[int(r["source_id"])]
            name = f"{schema}.{t} ({r['source_id']})"
            feat = t in FEATURE_TABLES
            out.setdefault(sid, []).append(H(name, periods, None, feat,
                                             ("classifier feature, counts only if it matches our period; " if feat else "") + "; ".join(notes + vals), unparsed))
    return out


FLAG_BAD = {"", "NOT_AVAILABLE", "NON_VARIABLE", "CONSTANT", "NONE", "NULL", "NAN"}
FEATURE_TABLES = {"vari_classifier_feature", "vari_gvd_classifier_feature"}      # generic LS frequencies of every processed source
BULK_FIRST = {"vari_classifier_feature", "vari_gvd_classifier_feature", "vari_summary", "vari_unsupervised"}   # too big for the ARI sync limit


def gaia_flag_hits(url, schema, ids, id_to_star, class_cols):
    """Flag-only information. DR3: phot_variable_flag, membership of vari_summary, vari_classifier_result class.
    DR4: gaia_source phot_variable_flag (VARIABLE / POSSIBLE count as flags; NON_VARIABLE and empty do not),
    phot_variable_best_class and score. The DR4 vari_summary (403 M rows: every processed source) and
    vari_classifier_result tables are too large for the ARI sync limit and add nothing beyond these gaia_source columns."""
    out = {}
    dr4 = schema == "gaiadr4"
    gs_cols = "source_id, phot_variable_flag" + (", phot_variable_best_class, phot_variable_score" if dr4 else "")
    d = tapq(url, f"SELECT {gs_cols} FROM {schema}.gaia_source WHERE source_id IN ({id_list(ids)})")
    for r in d.to_dict("records"):
        f = r["phot_variable_flag"].strip().upper()
        if f not in FLAG_BAD:
            extra = f" best_class={r.get('phot_variable_best_class', '')} score={r.get('phot_variable_score', '')}" if dr4 else ""
            out.setdefault(id_to_star[int(r["source_id"])], []).append(H(f"{schema} {r['source_id']} phot_variable_flag={r['phot_variable_flag']}{extra}", note="flag only"))
    if dr4:
        return out
    d = tapq(url, f"SELECT * FROM {schema}.vari_summary WHERE source_id IN ({id_list(ids)})")
    for r in d.to_dict("records"):
        ins = sorted(c[3:] for c, v in r.items() if c.startswith("in_vari_") and v.strip().lower() in ("true", "t", "1"))
        out.setdefault(id_to_star[int(r["source_id"])], []).append(H(f"{schema}.vari_summary in {','.join(ins) or '(none listed)'}", note="flag only"))
    d = tapq(url, f"SELECT source_id, {class_cols} FROM {schema}.vari_classifier_result WHERE source_id IN ({id_list(ids)})")
    for r in d.to_dict("records"):
        cls = "/".join(v for k, v in r.items() if k != "source_id" and v)
        out.setdefault(id_to_star[int(r["source_id"])], []).append(H(f"{schema}.vari_classifier_result {cls}", note="flag only"))
    return out


def dr4_map(stars):
    """DR3 source_id -> (list of DR4 ids, how). Matched through gaiadr4.dr3_neighbourhood (never by equal source_id):
    probable_match rows are kept, else the nearest row within 1 arcsec. A star with no neighbourhood row (the DR4 source may
    carry a different id) falls back to every gaiadr4.gaia_source within 1.5 arcsec of its DR3 position and says so."""
    if all(s.get("dr4_source_id") is not None for s in stars):     # the search ran on DR4: its own DR4 id is used as given
        return {s["source_id"]: ([int(s["dr4_source_id"])], "given (DR4 id of the search hit)") for s in stars}
    key = ("dr4map", tuple(sorted(s["source_id"] for s in stars)))
    with _TAP_LOCK:
        if key in _TAP_CACHE:
            return _TAP_CACHE[key]
    d = tap(ARI, "SELECT source_id, dr3_source_id, angular_distance, probable_match FROM gaiadr4.dr3_neighbourhood "
                 f"WHERE dr3_source_id IN ({id_list([s['source_id'] for s in stars])})")
    m = {}
    for dr3, g in d.groupby("dr3_source_id"):
        g = g.assign(ad=g.angular_distance.astype(float))        # milliarcsec
        good = g[g.probable_match.astype(str).isin(["1", "True", "true"])]
        pick = good if len(good) else g[g.ad <= 1000].nsmallest(1, "ad")
        if len(pick):
            m[int(dr3)] = ([int(x) for x in pick.source_id], "dr3_neighbourhood")
    for s in stars:
        if s["source_id"] in m:
            continue
        c = tap(ARI, "SELECT source_id FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                     f"CIRCLE('ICRS',{s['ra']},{s['dec']},{1.5 / 3600}))")
        ids = [int(x) for x in c.source_id]
        m[s["source_id"]] = (ids, "position fallback 1.5 arcsec (no dr3_neighbourhood row)")
    with _TAP_LOCK:
        _TAP_CACHE[key] = m
    return m


def gaia_source(kind, release):
    def run(stars):
        try:
            if release == "dr3":
                url, schema, ids = ESA, "gaiadr3", [s["source_id"] for s in stars if s.get("has_dr3", True)]
                id_to_star = {i: i for i in ids}
                cc = "best_class_name"
            else:
                m = dr4_map(stars)
                url, schema = ARI, "gaiadr4"
                id_to_star = {d4: d3 for d3, (l, how) in m.items() for d4 in l}
                ids = list(id_to_star)
                cc = "classifier_name, classifier_best_class_name"
            if not ids:
                return {s["source_id"]: R([], dict(note=f"no {release.upper()} counterpart")) for s in stars}
            res = (gaia_vari_hits(url, schema, ids, id_to_star) if kind == "vari"
                   else gaia_flag_hits(url, schema, ids, id_to_star, cc))
            return {s["source_id"]: R(res.get(s["source_id"], []),
                                     dict(dr4_ids=m[s["source_id"]][0], matched_by=m[s["source_id"]][1]) if release == "dr4"
                                     else (None if s.get("has_dr3", True) else dict(note="no DR3 counterpart; DR3 not queried")))
                    for s in stars}
        except Exception as e:
            return all_error(stars, f"{type(e).__name__}: {e}")
    return run


# ============================================================ ZVAR
def zvar_source(stars):
    u, p = os.environ.get("ZVAR_USERNAME"), os.environ.get("ZVAR_PASSWORD")
    if not u or not p:
        return all_error(stars, "ZVAR_USERNAME / ZVAR_PASSWORD not set")
    try:
        tok = http("POST", ZVAR_API + "/auth", tries=4, data=dict(username=u, password=p)).json()["access_token"]
        Hd = {"Authorization": "Bearer " + tok}
        out = {}
        for i in range(0, len(stars), 100):
            chunk = stars[i:i + 100]
            body = dict(positions=[dict(name=str(s["source_id"]), ra=float(s["ra"]), dec=float(s["dec"])) for s in chunk],
                        radius=CONE_ARCSEC, exclude_duplicate_freqs=False)
            res = http("POST", ZVAR_API + "/imdiff/cone_search", tries=5, backoff=20, timeout=600, json=body, headers=Hd).json()
            for s in chunk:
                srcs = res.get(str(s["source_id"])) or []
                hits = []
                for z in srcs:
                    ps = (z.get("periods") or []) + (z.get("periods_combined") or []) + (z.get("periods_long") or [])
                    pers = [q["period"] for q in ps if q.get("period")]
                    sig = max([q.get("significance") or 0 for q in ps], default=None)
                    hits.append(H(f"ZVAR psid {z.get('psid')} gaia {z.get('gaia_id')}", pers, None, False,
                                  f"{len(ps)} periods, max significance {sig}"))
                out[s["source_id"]] = R(hits, srcs)
        return out
    except Exception as e:
        return all_error(stars, f"{type(e).__name__}: {e}")


# ============================================================ SCoPe (bundles read by the workflow's matrix jobs)
def scope_source(stars):
    """Rows of the SCoPe release (Zenodo 20057104) for each Gaia id, from priorart/_scope/idx_<bundle>.parquet written
    by scopecheck/idx.py in 24 matrix jobs. If any bundle is missing the answer is incomplete, so every star is ERROR."""
    missing = [b for b in SCOPE_BUNDLES if not os.path.exists(os.path.join(SCOPE_DIR, f"idx_{b}.parquet"))]
    if missing:
        return all_error(stars, f"SCoPe bundles missing: {','.join(missing)}")
    try:
        S = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(SCOPE_DIR, "idx_*.parquet")))], ignore_index=True)
    except Exception as e:
        return all_error(stars, f"{type(e).__name__}: {e}")
    out = {}
    # position match only if every bundle index was built with positions (idx.py writes ra/dec only then)
    has_pos = all({"ra", "dec"} <= set(pd.read_parquet(f).columns)
                  for f in glob.glob(os.path.join(SCOPE_DIR, "idx_*.parquet")))
    for s in stars:
        if len(S):
            by_id = (S.gaia_id == s["source_id"]) if s.get("has_dr3", True) else pd.Series(False, index=S.index)
            if has_pos:                          # position match too (idx files built with the candidates' ra, dec)
                near = (S.dec - s["dec"]).abs() < CONE_ARCSEC / 3600
                sep = pd.Series(float("inf"), index=S.index)
                sep[near] = [sep_arcsec(s["ra"], s["dec"], a, b) for a, b in zip(S.ra[near], S.dec[near])]
                by_id = by_id | (sep <= CONE_ARCSEC)
            d = S[by_id]
        else:
            d = S
        if not s.get("has_dr3", True) and not has_pos:
            out[s["source_id"]] = R(error="no DR3 id and the SCoPe index carries no positions")
            continue
        if not len(d):
            out[s["source_id"]] = R([], [])
            continue
        vnv = d[["vnv_xgb", "vnv_dnn"]].max(axis=1)
        var = d[vnv >= 0.5]
        raw = d.assign(vnv=vnv).to_dict("records")
        i = int(vnv.values.argmax())
        info = f"max vnv {vnv.max():.2f}, class {d.class1.iloc[i]} p={d.p1.iloc[i]:.2f}, {len(d)} light curves"
        if len(var):
            out[s["source_id"]] = R([H("SCoPe " + info, [p for p in var.period.tolist() if p and p > 0], None, False, "periods of rows with vnv>=0.5")], raw)
        else:
            out[s["source_id"]] = R([H("SCoPe below threshold: " + info, [], None, False,
                                       "present with vnv<0.5; periods " + ",".join(f"{p:.5g}" for p in d.period.tolist()[:6]))], raw)
    return out


# ============================================================ registry
class Source:
    def __init__(self, key, desc, url, radius, fn, listed=True):
        self.key, self.desc, self.url, self.radius, self.fn = key, desc, url, radius, fn


def registry():
    reg = [
        Source("gaia_dr3_flag", "Gaia DR3 phot_variable_flag, vari_summary membership, vari_classifier_result class (flag only)", ESA, "exact source_id", gaia_source("flag", "dr3")),
        Source("gaia_dr3_vari", "Gaia DR3 every vari_* table with a period or frequency column (discovered from TAP_SCHEMA)", ESA, "exact source_id", gaia_source("vari", "dr3")),
        Source("gaia_dr4_flag", "Gaia DR4 phot_variable_flag / best_class / score, vari_summary membership, vari_classifier_result (flag only); DR4 ids via gaiadr4.dr3_neighbourhood", ARI, "exact id via dr3_neighbourhood", gaia_source("flag", "dr4")),
        Source("gaia_dr4_vari", "Gaia DR4 every vari_* table with a period or frequency column (discovered from TAP_SCHEMA)", ARI, "exact id via dr3_neighbourhood", gaia_source("vari", "dr4")),
        Source("vsx_live", "AAVSO VSX live API (entries within 5 arcsec count; 5-30 arcsec count only if the period matches)", "https://vsx.aavso.org/index.php?view=api.list", "5 arcsec (30 with period match)", per_star(vsx_fn, 4)),
        Source("simbad", "SIMBAD TAP, variable object types and variable-survey identifiers (flag only)", SIMBAD, f"{CONE_ARCSEC:g} arcsec", per_star(simbad_fn, 4)),
        Source("alerce", "ALeRCE ZTF objects: lc_classifier periodic class (p>=0.5) with Multiband_period / Period_band", "https://api.alerce.online/ztf/v1", f"{CONE_ARCSEC:g} arcsec", per_star(alerce_fn, 4)),
        Source("zvar", "ZVAR DR1 (Graham+2026, arXiv:2611.16166) periodogram periods, API with Deepnil's login (secrets)", ZVAR_API, f"{CONE_ARCSEC:g} arcsec", zvar_source),
        Source("scope", "SCoPe release (Healy+, Zenodo 20057104): all 24 bundles, rows with vnv>=0.5 give periods", "https://zenodo.org/records/20057104", f"exact Gaia EDR3 id, or {CONE_ARCSEC:g} arcsec when the idx files carry positions", scope_source),
        Source("vanroestel", "van Roestel ZTF eclipsing white dwarfs (local copy data_vanroestel_ewd.csv)", "data_vanroestel_ewd.csv", f"{CONE_ARCSEC:g} arcsec", per_star(vanroestel_fn, 4)),
        Source("snad", "SNAD catalogue (snad.space/catalog/snad_catalog.csv), flag only", SNAD_URL, f"{CONE_ARCSEC:g} arcsec", snad_source),
    ]
    for k, (cid, pc, desc, flag) in CURATED.items():
        reg.append(Source("viz_" + k, f"VizieR {cid}: {desc}", f"https://vizier.cds.unistra.fr/viz-bin/VizieR?-source={cid}", f"{VSX_ARCSEC if k == 'VSX_vizier' else CONE_ARCSEC:g} arcsec", make_vizier_source(k)))
    reg.append(Source("viz_all_index", "FULL VizieR index (every catalogue with an entry within the cone); catalogues whose title matches a variability keyword are re-queried and any period column read", INDEX_MIRRORS[0], f"{CONE_ARCSEC:g} arcsec", per_star(vizier_all_fn, 3)))
    return reg
