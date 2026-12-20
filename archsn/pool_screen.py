"""Channel 21 funnel audit, step 1: screen the never-vetted groups of the sealed pool (archsn/private/pool.parquet.age,
column `group`: orphan 7,834 / rest 22,273 / nuclear 1,578) against known objects, so that only genuinely new flares go
to TNS.  Service fallback chains live in archsn/pool_checks.py; every check records which service answered (<check>_src).

Per candidate (all radii frozen here, before results are opened):
  tns     : browser-side TNS match (archsn/private/pool_tnsmatch.parquet.age, column tns_browser = 'clear' | TNS name |
            'n/a'); rows it does not cover fall back to the public objects CSV / live cone (3"); OSC within 10" (old cut)
  mq      : Milliquas v8 (VizieR VII/294) within 2"  -> known quasar / AGN        [VizieR mirrors CfA, IDIA, ..., cones]
  simbad  : nearest SIMBAD object within 3" (CDS TAP -> CfA TAP -> NED cone); QSO/AGN/Seyfert/blazar, SN/TDE, any star
  vsx     : VSX (B/vsx/vsx) within 3"
  astrom  : nearest Gaia DR4 source within 1", parallax or proper motion > 5 sigma -> known_star  [Gaia CDN -> ESA TAP]
  bright  : Gaia DR4 source with G < 13 within 60" -> artefact                                    [Gaia CDN -> ESA TAP]
  gsa     : Gaia Science Alert (DR4 ScienceAlerts table) on the candidate or a DR4 source within 3" -> known_alert
  crts    : CRTS transient (nesssi.cacr.caltech.edu lists) within 3" -> known_alert
  host    : Gaia DR3 PGal >= 0.5 within 30" (orphan / rest shortlist only)
status (first that applies): known_tns > known_alert > known_qso > probable_qso_gaia (Gaia DSC p_quasar>=0.5) > known_simbad > known_star > artefact > incomplete
(any check failed, or tns_browser not 'clear') > NEW.  NEW only if every check answered and passed and tns_browser=='clear'.

usage: python archsn/pool_screen.py OUTDIR [--groups nuclear,orphan,rest] [--shard I --nshards N] [--limit N]
       python archsn/pool_screen.py OUTDIR --recheck SCREEN.parquet.age [--shard I --nshards N]
         (only rows still incomplete; only their failed checks are redone)
env  : SEARCHCHEV_AGE_KEY (or --key FILE), GAIA_CACHE (per-pixel Gaia cache dir), optional TNS_CSV
Nothing private is printed: logs carry counts, service names and HTTP status codes only.  OUTDIR/screen.parquet must be
sealed by the caller before it leaves the machine; OUTDIR/counts.csv holds aggregate counts only.
"""
import os, io, time, zipfile, argparse, numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = os.path.dirname(os.path.abspath(__file__))
def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

R_TNS, R_TNS_INFO, R_OSC, R_MQ, R_SIMBAD, R_BRIGHT, R_HOST = 3.0, 10.0, 10.0, 2.0, 3.0, 60.0, 30.0
VIZ_SERVERS = ["vizier.cfa.harvard.edu", "vizier.cds.unistra.fr", "vizier.iucaa.in", "vizier.idia.ac.za"]
SIMBAD_TAP = ["https://simbad.cds.unistra.fr/simbad/sim-tap", "https://simbad.cfa.harvard.edu/simbad/sim-tap"]
UA = {"User-Agent": "Mozilla/5.0 (SearchChev research)"}

QSO_T = {"QSO", "Q?", "AGN", "AG?", "Sy1", "Sy2", "SyG", "Sy?", "Bla", "Bz?", "BLL", "BL?", "OVV", "LIN", "LI?",
         "gLe", "LeQ", "Seyfert", "Seyfert_1", "Seyfert_2", "Blazar", "BLLac", "QSO_Candidate", "AGN_Candidate"}
SN_T = {"SN", "SN*", "SN?", "SN*?", "TDE", "TDE?", "SNR", "SNR?", "Nova", "No*", "No?", "No*?", "ev", "GRB"}
NOT_STAR = {"G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "GrG", "CGG", "ClG", "SCG", "LSB", "bCG", "SBG", "H2G", "EmG",
            "rG", "G?", "Rad", "X", "IR", "UV", "gam", "mR", "cm", "mm", "smm", "HI", "Opt", "EmO", "?", "err", "Unknown",
            "Galaxy", "Radio", "X-ray", "Infrared", "ULX", "ULX?", "LensedImage", "Lev", "gB", "PoG"} | QSO_T | SN_T


def unseal(path, keyfile=None):
    from pyrage import x25519, decrypt
    txt = open(keyfile).read() if keyfile else os.environ["SEARCHCHEV_AGE_KEY"]
    ids = [x25519.Identity.from_str(l.strip()) for l in txt.splitlines() if l.strip().startswith("AGE-SECRET-KEY")]
    return decrypt(open(path, "rb").read(), ids)


def chunks(df, n):
    for i in range(0, len(df), n): yield df.iloc[i:i + n]


def match_table(P, ra, dec, r_arcsec):
    """(index into catalogue, separation arcsec) of the nearest catalogue entry per row; -1 / nan beyond r."""
    if len(ra) == 0: return np.full(len(P), -1), np.full(len(P), np.nan)
    j, s, _ = SkyCoord(P.ra.values * u.deg, P.dec.values * u.deg).match_to_catalog_sky(SkyCoord(ra * u.deg, dec * u.deg))
    s = s.arcsec; ok = s <= r_arcsec
    return np.where(ok, j, -1), np.where(ok, s, np.nan)


# ------------------------------------------------------------------------------------------------ TNS
def read_tns_csv(path):
    raw = open(path, "rb").read()
    if raw[:2] == b"PK":
        z = zipfile.ZipFile(io.BytesIO(raw)); raw = z.read([n for n in z.namelist() if n.endswith(".csv")][0])
    lines = raw.decode("utf-8", "replace").splitlines()
    h = next(i for i, l in enumerate(lines[:5]) if "ra" in l.lower() and "name" in l.lower())   # first line is a date stamp
    T = pd.read_csv(io.StringIO("\n".join(lines[h:])), low_memory=False)
    T.columns = [c.strip().strip('"').lower() for c in T.columns]
    dec = "declination" if "declination" in T.columns else "dec"
    name = (T.get("name_prefix", "").astype(str).str.replace("nan", "") + T["name"].astype(str)) if "name_prefix" in T.columns else T["name"].astype(str)
    out = pd.DataFrame(dict(name=name, ra=pd.to_numeric(T["ra"], errors="coerce"), dec=pd.to_numeric(T[dec], errors="coerce"),
                            type=T["type"].astype(str) if "type" in T.columns else ""))
    out = out.dropna(subset=["ra", "dec"])
    if len(out) < 100000: raise RuntimeError("TNS CSV implausibly small")      # truncated / wrong file -> TNS check incomplete
    return out


def tns_cone(ra, dec, S, tries=6):
    """Nearest TNS object within R_TNS_INFO by the public web search (anonymous limit: 2 cone searches per 60 s per IP,
    honoured through the x-cone-rate-limit-* headers).  Returns (name, sep, type) or ('', nan, '');
    raises RuntimeError if TNS did not answer."""
    for k in range(tries):
        try:
            r = S.get("https://www.wis-tns.org/search", params=dict(ra=f"{ra:.6f}", decl=f"{dec:.6f}", radius=R_TNS_INFO,
                      coords_unit="arcsec", format="csv", num_page=50), headers=UA, timeout=60)
            rem, rst = r.headers.get("x-cone-rate-limit-remaining"), r.headers.get("x-cone-rate-limit-reset")
            if r.status_code == 200 and r.text.startswith('"ID"'):
                if rem is not None and int(rem) <= 0: time.sleep(int(rst or 60) + 1)
                d = pd.read_csv(io.StringIO(r.text))
                if not len(d): return "", np.nan, ""
                c = SkyCoord(d["RA"].astype(str).values, d["DEC"].astype(str).values, unit=(u.hourangle, u.deg)) \
                    if ":" in str(d["RA"].iloc[0]) else SkyCoord(d["RA"].values * u.deg, d["DEC"].values * u.deg)
                s = c.separation(SkyCoord(ra * u.deg, dec * u.deg)).arcsec; i = int(np.argmin(s))
                return str(d["Name"].iloc[i]), float(s[i]), str(d["Obj. Type"].iloc[i])
            if r.status_code != 429: log("  tns http", r.status_code)
            time.sleep(int(rst or 60) + 1 if r.status_code == 429 else 10 * (k + 1))
        except (requests.RequestException, ValueError) as e:
            log("  tns error", type(e).__name__); time.sleep(10 * (k + 1))
    raise RuntimeError("TNS cone search failed")


def tns_screen(P, todo):
    """Fill tns_* columns.  With TNS_CSV (public objects file) every row is matched; otherwise only rows in `todo`
    (those not already known / artefact) get a live cone search, within TNS_CONE_BUDGET seconds."""
    P["tns_name"] = ""; P["tns_sep"] = np.nan; P["tns_type"] = ""; P["tns_ok"] = False; P["tns_source"] = "none"
    path = os.environ.get("TNS_CSV", "")
    if path and os.path.isfile(path):
        T = read_tns_csv(path); log("tns csv objects", len(T))
        j, s = match_table(P, T.ra.values, T.dec.values, R_TNS_INFO)
        P["tns_name"] = np.where(j >= 0, T.name.values[np.maximum(j, 0)], "")
        P["tns_type"] = np.where(j >= 0, T.type.values[np.maximum(j, 0)], "")
        P["tns_sep"] = s; P["tns_ok"] = True; P["tns_source"] = "csv"
        return
    idx = np.flatnonzero(todo); budget = float(os.environ.get("TNS_CONE_BUDGET", "16000")); t0 = time.time()
    log("no TNS CSV: live cone search for", len(idx), "rows not already known")
    S = requests.Session(); fails = 0
    for n, i in enumerate(idx):
        if time.time() - t0 > budget or fails >= 10:
            log("  tns cone stopped (budget or failures) after", n); break
        try:
            a, b, c = tns_cone(P.ra.values[i], P.dec.values[i], S); fails = 0
            P.loc[i, ["tns_name", "tns_sep", "tns_type", "tns_ok", "tns_source"]] = [a, b, c, True, "cone"]
        except RuntimeError:
            fails += 1
        if n % 20 == 19: log("  tns cone", n + 1, "of", len(idx))


from pool_checks import viz_batch, nearest, simbad_chain, astrom_bright, crts_match, ned_class


def otype_class(ot):
    ot = str(ot).strip()
    if ot in ("", "nan", "None"): return ""
    if ot in QSO_T: return "qso"
    if ot in SN_T: return "sn"
    if ot not in NOT_STAR and (ot.endswith("*") or ot.endswith("*?") or ot in ("Star", "PM*", "HMXB", "LMXB", "XB*", "CV*",
            "WD*", "BD*", "Psr", "PN", "EB*", "RR*", "Mi*", "LP*", "BH", "HXB", "LXB", "XB", "CV", "Ce*", "Pu*")): return "star"
    return ""




CHECKS = ("mq", "vsx", "simbad", "astrom", "bright", "gsa", "crts", "host")


def setcol(P, rows, a, vals, numeric):
    if numeric:
        if a not in P: P[a] = np.nan
        P[a] = pd.to_numeric(P[a], errors="coerce")
        P.loc[rows, a] = pd.to_numeric(pd.Series(vals), errors="coerce").values
    else:
        if a not in P: P[a] = ""
        P[a] = P[a].astype(object)
        P.loc[rows, a] = pd.Series(vals, dtype=object).fillna("").astype(str).values


def run_checks(P, need):
    """need: check -> list of row positions to (re)do.  Sets per-row <check>_ok and <check>_src columns."""
    for k in CHECKS:
        if k + "_ok" not in P: P[k + "_ok"] = False
        P[k + "_ok"] = P[k + "_ok"].fillna(False).astype(bool)
        if k + "_src" not in P: P[k + "_src"] = ""
        P[k + "_src"] = P[k + "_src"].astype(object).fillna("")
    def viz(k, rows, cat, rad, cols, filt=None, fill=None):
        if not rows: return
        Q = P.iloc[rows].reset_index(drop=True)
        try:
            t, srv = viz_batch(Q, cat, rad, cols, filt)
            fill(rows, Q, t); P.loc[rows, k + "_ok"] = True; P.loc[rows, k + "_src"] = srv
            log(k, "done", len(rows), "rows via", srv)
        except Exception as e:
            import traceback
            P.loc[rows, k + "_ok"] = False; log(k, "UNAVAILABLE", type(e).__name__, len(rows), "rows",
                                                [f"{os.path.basename(f.filename)}:{f.lineno}" for f in traceback.extract_tb(e.__traceback__)][:4])

    def f_mq(rows, Q, t):
        t = nearest(t, len(Q))
        for a, b in (("mq_name", "Name"), ("mq_type", "Type"), ("mq_z", "z"), ("mq_sep", "_r")):
            if a not in P: P[a] = np.nan
            setcol(P, rows, a, t[b].values, a in ("mq_z", "mq_sep"))
    viz("mq", need.get("mq", []), "VII/294", R_MQ, ["Name", "Type", "z", "RAJ2000", "DEJ2000"], fill=f_mq)

    def f_vsx(rows, Q, t):
        t = nearest(t, len(Q))
        for a, b in (("vsx_name", "Name"), ("vsx_type", "Type"), ("vsx_sep", "_r")):
            if a not in P: P[a] = np.nan
            setcol(P, rows, a, t[b].values, a == "vsx_sep")
    viz("vsx", need.get("vsx", []), "B/vsx/vsx", R_SIMBAD, ["Name", "Type", "RAJ2000", "DEJ2000"], fill=f_vsx)

    rows = sorted(set(need.get("astrom", [])) | set(need.get("bright", [])) | set(need.get("gsa", [])))
    if rows:
        try:
            ok, bad = astrom_bright(P, rows)
        except Exception as e:
            log("gaia UNAVAILABLE", type(e).__name__); ok, bad = [], rows
        for k in ("astrom", "bright", "gsa"):
            P.loc[ok, k + "_ok"] = True; P.loc[bad, k + "_ok"] = False
            P.loc[ok, k + "_src"] = P.loc[ok, "astrom_src"].values
        log("gaia astrometry/bright/alerts answered", len(ok), "failed", len(bad), P.loc[ok, "astrom_src"].value_counts().to_dict())

    rows = need.get("crts", [])
    if rows:
        try:
            crts_match(P, rows); P.loc[rows, "crts_ok"] = True; P.loc[rows, "crts_src"] = "nesssi"; log("crts done", len(rows))
        except Exception as e:
            P.loc[rows, "crts_ok"] = False; log("crts UNAVAILABLE", type(e).__name__)

    rows = [r for r in need.get("host", []) if P["group"].values[r] != "nuclear"]
    for r in need.get("host", []):
        if P["group"].values[r] == "nuclear": P.loc[r, ["host_ok", "host_src"]] = [True, "n/a"]
    def f_host(rows, Q, t):
        t = t[t["Source"].astype("int64").values != Q.source_id.values[t["row"].astype(int).values]] if len(t) else t
        t = nearest(t, len(Q))
        for a, b in (("host_g", "Gmag"), ("host_sep", "_r")):
            setcol(P, rows, a, t[b].values, True)
    viz("host", rows, "I/355/gaiadr3", R_HOST, ["Source", "Gmag", "PGal", "RA_ICRS", "DE_ICRS"], {"PGal": ">=0.5"}, fill=f_host)

    # SIMBAD/NED last, and only for rows the cheaper checks left unresolved (NED answers one row at a time).
    rows = need.get("simbad", [])
    if rows:
        def num(c): return pd.to_numeric(P[c], errors="coerce") if c in P else pd.Series(np.nan, index=P.index)
        resolved = (num("mq_sep") <= R_MQ) | num("vsx_sep").notna() | (num("p_quasar") >= 0.5) \
                   | (num("plx_snr") > 5) | (num("pm_snr") > 5) | num("bright_g").notna() \
                   | (P.get("gsa_name", pd.Series("", index=P.index)).fillna("") != "") \
                   | (P.get("crts_name", pd.Series("", index=P.index)).fillna("") != "")
        skip = [r for r in rows if bool(resolved.iloc[r])]
        rows = [r for r in rows if not bool(resolved.iloc[r])]
        P.loc[skip, "simbad_ok"] = True; P.loc[skip, "simbad_src"] = "skipped:resolved"
        log("simbad/ned skipped for", len(skip), "already-resolved rows; querying", len(rows))
        if rows:
            ok, bad = simbad_chain(P, rows)
            P.loc[ok, "simbad_ok"] = True; P.loc[bad, "simbad_ok"] = False
            log("simbad answered", len(ok), "failed", len(bad), P.loc[ok, "simbad_src"].value_counts().to_dict())



def load_tnsmatch(P, path, key):
    """tns_browser from the browser-side TNS match (sealed parquet with source_id + tns_browser)."""
    if not path or not os.path.isfile(path):
        if "tns_browser" not in P: P["tns_browser"] = "n/a"
        log("no TNS browser match file"); return False
    T = pd.read_parquet(io.BytesIO(unseal(path, key)), columns=["source_id", "tns_browser"])
    m = dict(zip(T.source_id.astype("int64"), T.tns_browser.astype(str)))
    prev = P["tns_browser"].fillna("n/a").astype(str).values if "tns_browser" in P else ["n/a"] * len(P)
    P["tns_browser"] = [m.get(int(s), pv) for s, pv in zip(P.source_id.values, prev)]     # keep an earlier cone/CSV answer
    log("tns browser match: clear", int((P.tns_browser == "clear").sum()), "known",
        int((~P.tns_browser.isin(["clear", "n/a"])).sum()), "n/a", int((P.tns_browser == "n/a").sum()))
    return True


def classify(P):
    for c in ("mq_sep", "simbad_sep", "vsx_sep", "plx_snr", "pm_snr", "bright_g", "host_sep", "tns_sep", "gsa_sep", "crts_sep"):
        if c not in P: P[c] = np.nan
        P[c] = pd.to_numeric(P[c], errors="coerce")
    for c in ("simbad_otype", "osc", "gsa_name", "crts_name"):
        if c not in P: P[c] = ""
    ot = P["simbad_otype"].fillna("").astype(str)
    P["simbad_class"] = [ned_class(o[4:]) if o.startswith("NED:") else otype_class(o) for o in ot]
    tb = P["tns_browser"].fillna("n/a").astype(str)
    known_tns = (P.tns_sep.fillna(99) <= R_TNS) | (P.osc.fillna("") != "") | ~tb.isin(["clear", "n/a", ""])
    known_alert = (P.gsa_name.fillna("") != "") | (P.crts_name.fillna("") != "")
    known_qso = (P.mq_sep.fillna(99) <= R_MQ) | (P.simbad_class == "qso")
    # Gaia DR3 DSC quasar probability (added 20 Dec 2026, after 5 'NEW' rows turned out quasar-like): >= 0.5 -> probable quasar
    gaia_qso = (pd.to_numeric(P["p_quasar"], errors="coerce").fillna(0) >= 0.5 if "p_quasar" in P else pd.Series(False, index=P.index))
    known_sb = P.simbad_class.isin(["sn", "star"])
    known_star = P.vsx_sep.notna() | (P.plx_snr.fillna(0) > 5) | (P.pm_snr.fillna(0) > 5)
    artefact = P.bright_g.notna()
    complete = (tb == "clear")
    for k in CHECKS:
        if k + "_ok" not in P: P[k + "_ok"] = False
        complete &= P[k + "_ok"].fillna(False).astype(bool)
    P["status"] = np.select([known_tns, known_alert, known_qso, gaia_qso, known_sb, known_star, artefact, ~complete],
                            ["known_tns", "known_alert", "known_qso", "probable_qso_gaia", "known_simbad", "known_star", "artefact", "incomplete"], "NEW")
    hosted = P.host_sep.notna()
    galaxy_like = (P.host_sep.fillna(99) <= 1.5) | (pd.to_numeric(P.p_galaxy, errors="coerce").fillna(0) >= 0.5)
    new = P.status == "NEW"
    P["shortlist"] = np.where(P["group"] == "nuclear", new, np.where(P["group"] == "orphan", hosted & new, (galaxy_like | hosted) & new))
    P["tns_within_10"] = P.tns_sep.notna()


def write_out(P, out):
    P.to_parquet(os.path.join(out, "screen.parquet"))
    cnt = P.groupby(["group", "status"]).size().rename("n").reset_index()
    cnt = pd.concat([cnt, P.groupby("group").agg(n=("source_id", "size")).reset_index().assign(status="ALL"),
                     P.groupby("group").agg(n=("shortlist", "sum")).reset_index().assign(status="info_shortlist")], ignore_index=True)
    for k in CHECKS:
        cnt.loc[len(cnt)] = ["*", f"check_failed_{k}", int((~P[k + "_ok"].astype(bool)).sum())]
        for s, v in P.loc[P[k + "_ok"].astype(bool), k + "_src"].astype(str).value_counts().items():
            cnt.loc[len(cnt)] = ["*", f"src_{k}_{s}", int(v)]
    for s, v in P.tns_browser.map(lambda x: x if x in ("clear", "n/a") else "known").value_counts().items():
        cnt.loc[len(cnt)] = ["*", f"tns_browser_{s}", int(v)]
    cnt.to_csv(os.path.join(out, "counts.csv"), index=False)     # aggregate counts only: safe to publish
    log("\n" + cnt.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--groups", default="nuclear"); ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--key")
    ap.add_argument("--pool", default=os.path.join(ROOT, "private", "pool.parquet.age"))
    ap.add_argument("--tnsmatch", default=os.path.join(ROOT, "private", "pool_tnsmatch.parquet.age"))
    ap.add_argument("--recheck", help="sealed screen.parquet.age of an earlier run: redo only failed checks of incomplete rows")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

    if a.recheck:
        P = pd.read_parquet(io.BytesIO(unseal(a.recheck, a.key)))
        load_tnsmatch(P, a.tnsmatch, a.key); classify(P)
        P = P[P.status == "incomplete"].sort_values("source_id").reset_index(drop=True)
        P = P.iloc[a.shard::a.nshards].reset_index(drop=True)
        if a.limit: P = P.iloc[:a.limit].reset_index(drop=True)
        for k in CHECKS:
            if k + "_ok" not in P: P[k + "_ok"] = False
        need = {k: list(np.flatnonzero(~P[k + "_ok"].fillna(False).astype(bool).values)) for k in CHECKS}
        log("recheck shard", a.shard, "of", a.nshards, "incomplete rows", len(P), {k: len(v) for k, v in need.items()})
    else:
        P = pd.read_parquet(io.BytesIO(unseal(a.pool, a.key)))
        log("pool", len(P), P["group"].value_counts().to_dict())
        groups = [g.strip() for g in a.groups.split(",") if g.strip()]
        P = P[P["group"].isin(groups)].sort_values("source_id").reset_index(drop=True)
        P = P.iloc[a.shard::a.nshards].reset_index(drop=True)
        if a.limit: P = P.iloc[:a.limit].reset_index(drop=True)
        log("shard", a.shard, "of", a.nshards, "rows", len(P), P["group"].value_counts().to_dict())
        O = pd.read_csv(os.path.join(ROOT, "osc_positions.csv.gz"))
        j, s = match_table(P, O.ra.values, O.dec.values, R_OSC)
        P["osc"] = np.where(j >= 0, O.name.values[np.maximum(j, 0)], ""); P["osc_sep"] = s
        load_tnsmatch(P, a.tnsmatch, a.key)
        need = {k: list(range(len(P))) for k in CHECKS}

    run_checks(P, need)
    na = (P.tns_browser == "n/a").values
    if na.any() and not a.recheck:      # rows the browser match does not cover: old TNS route (CSV, else live cone)
        try:
            tns_screen(P, na)
            hit = na & P.tns_ok.values.astype(bool)
            known = P.tns_sep.fillna(99).values <= R_TNS
            P.loc[hit, "tns_browser"] = np.where(known[hit], P.tns_name.astype(str).values[hit], "clear")
            log("tns (non-browser) answered", int(hit.sum()), "of", int(na.sum()))
        except Exception as e:
            log("tns UNAVAILABLE", type(e).__name__)
    classify(P)
    write_out(P, a.out)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:      # tracebacks can carry data values: log type and code locations only
        import sys, traceback
        log("FATAL", type(e).__name__, [f"{os.path.basename(f.filename)}:{f.lineno}" for f in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
