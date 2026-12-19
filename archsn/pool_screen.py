"""Channel 21 funnel audit, step 1: screen the never-vetted groups of the sealed pool (archsn/private/pool.parquet.age,
column `group`: orphan 7,834 / rest 22,273 / nuclear 1,578) against known objects, so that only genuinely new flares go
to TNS.  No ARI Gaia TAP any more (502/503 on every run): every Gaia lookup goes through the VizieR mirrors
(I/355/gaiadr3), and the candidate's own Gaia classifier output (p_galaxy, p_quasar) is already in the pool.

Per candidate (all radii frozen here, before results are opened):
  tns     : TNS object within 3"  (public objects CSV if available, else live TNS cone search, 10" radius kept for info)
  osc     : Open Supernova Catalog entry within 10" (archsn/osc_positions.csv.gz; old cut, kept)
  mq      : Milliquas v8 (VizieR VII/294) within 2"  -> known quasar / AGN
  simbad  : nearest SIMBAD object within 3" (main_id, otype); QSO/AGN/Seyfert/BL Lac/blazar, SN/TDE, any star or
            variable-star type -> known
  bright  : Gaia DR3 source with G < 13 within 60"  (artefact cut, old rule)
  host    : Gaia DR3 source with PGal >= 0.5 within 30" other than the candidate (orphan / rest shortlist only)
  vsx     : VSX (B/vsx/vsx) within 3"; astrom: the candidate's own Gaia DR3 parallax or proper motion > 5 sigma
            (nearest DR3 source within 1")  -> known_star  (works when SIMBAD is down)
status (first that applies): known_tns > known_qso > known_simbad > known_star > artefact > incomplete (a lookup other
than SIMBAD failed) > NEW_nosimbad (all passed but SIMBAD unreachable) > NEW
The old shortlist rule for orphan / rest (galaxy host or galaxy-like, no bright star, not stellar, not known SN) is kept
as column `shortlist`.

usage: python archsn/pool_screen.py OUTDIR [--groups nuclear,orphan,rest] [--shard I --nshards N] [--limit N]
env  : SEARCHCHEV_AGE_KEY (or --key FILE), optional TNS_CSV (path to tns_public_objects.csv[.zip])
Nothing private is printed: logs carry counts and HTTP status codes only.  OUTDIR/screen.parquet must be sealed by
the caller before it leaves the machine; OUTDIR/counts.csv holds aggregate counts only.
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


# ------------------------------------------------------------------------------------------------ VizieR (mirrors)
_good = {"srv": None}

def viz_batch(P, catalog, radius, columns, filters=None, chunk=200):
    """All catalogue rows within radius of each candidate, with column 'row' = position in P.  Raises on failure."""
    from astroquery.vizier import Vizier
    out = []
    P = P.reset_index(drop=True)
    for c in chunks(P.assign(row=P.index), chunk):
        sc = SkyCoord(c.ra.values * u.deg, c.dec.values * u.deg)
        order = ([_good["srv"]] if _good["srv"] else []) + [s for s in VIZ_SERVERS if s != _good["srv"]]
        last = None
        for k, srv in enumerate(order * 2):
            try:
                v = Vizier(vizier_server=srv, columns=["_q", "_r"] + columns, column_filters=filters or {}, row_limit=-1, timeout=300)
                tl = v.query_region(sc, radius=radius * u.arcsec, catalog=catalog)
                _good["srv"] = srv
                if len(tl):
                    t = tl[0].to_pandas()
                    t["row"] = c.row.values[t["_q"].values.astype(int) - 1] if "_q" in t else c.row.values[0]
                    rc, dc = [x for x in t.columns if x in ("RAJ2000", "RA_ICRS")][0], [x for x in t.columns if x in ("DEJ2000", "DE_ICRS")][0]
                    t["_r"] = SkyCoord(t[rc].values * u.deg, t[dc].values * u.deg).separation(
                        SkyCoord(P.ra.values[t.row.values] * u.deg, P.dec.values[t.row.values] * u.deg)).arcsec   # own sep, arcsec
                    out.append(t[t["_r"] <= radius + 0.01])
                break
            except Exception as e:
                last = e; log("  vizier", catalog, srv, type(e).__name__); time.sleep(5 * (k + 1))
        else:
            raise RuntimeError(f"VizieR {catalog}: {type(last).__name__}")
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["_q", "_r", "row"] + columns)


def nearest(t, P, key="_r"):
    t = t.sort_values(key).drop_duplicates("row")
    return t.set_index("row").reindex(range(len(P)))


# ------------------------------------------------------------------------------------------------ SIMBAD (TAP upload)
def simbad_batch(P, chunk=300):
    out = []
    up = pd.DataFrame(dict(rid=np.arange(len(P)), ra=P.ra.values, dec=P.dec.values))
    q = f"""SELECT t.rid, b.main_id, b.otype,
        DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', t.ra, t.dec))*3600 AS simbad_sep
        FROM TAP_UPLOAD.t AS t JOIN basic AS b
        ON 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', t.ra, t.dec, {R_SIMBAD}/3600))"""
    for c in chunks(up, chunk):
        buf = io.BytesIO(); Table.from_pandas(c).write(buf, format="votable"); data = buf.getvalue()
        for k in range(4):
            url = SIMBAD_TAP[k % len(SIMBAD_TAP)]
            try:
                r = requests.post(url + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC="200000",
                                  UPLOAD="t,param:t"), files={"t": ("t.xml", data)}, timeout=300)
                if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                    out.append(pd.read_csv(io.StringIO(r.text)).rename(columns={"rid": "row"})); break
                log("  simbad http", r.status_code)        # never print the body
            except requests.RequestException as e:
                log("  simbad error", type(e).__name__)
            time.sleep(10 * (k + 1))
        else:
            raise RuntimeError("SIMBAD TAP failed")
    S = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["row", "main_id", "otype", "simbad_sep"])
    return nearest(S, P, "simbad_sep")


def otype_class(ot):
    ot = str(ot).strip()
    if ot in ("", "nan", "None"): return ""
    if ot in QSO_T: return "qso"
    if ot in SN_T: return "sn"
    if ot not in NOT_STAR and (ot.endswith("*") or ot.endswith("*?") or ot in ("Star", "PM*", "HMXB", "LMXB", "XB*", "CV*",
            "WD*", "BD*", "Psr", "PN", "EB*", "RR*", "Mi*", "LP*", "BH", "HXB", "LXB", "XB", "CV", "Ce*", "Pu*")): return "star"
    return ""


def run_check(name, fn, P):
    try:
        fn(); P[name + "_ok"] = True; log(name, "done")
    except Exception as e:
        P[name + "_ok"] = False; log(name, "UNAVAILABLE", type(e).__name__)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--groups", default="nuclear"); ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--key")
    ap.add_argument("--pool", default=os.path.join(ROOT, "private", "pool.parquet.age"))
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    P = pd.read_parquet(io.BytesIO(unseal(a.pool, a.key)))
    log("pool", len(P), P["group"].value_counts().to_dict())
    groups = [g.strip() for g in a.groups.split(",") if g.strip()]
    P = P[P["group"].isin(groups)].sort_values("source_id").reset_index(drop=True)
    P = P.iloc[a.shard::a.nshards].reset_index(drop=True)
    if a.limit: P = P.iloc[:a.limit].reset_index(drop=True)
    log("shard", a.shard, "of", a.nshards, "rows", len(P), P["group"].value_counts().to_dict())

    # OSC
    O = pd.read_csv(os.path.join(ROOT, "osc_positions.csv.gz"))
    j, s = match_table(P, O.ra.values, O.dec.values, R_OSC)
    P["osc"] = np.where(j >= 0, O.name.values[np.maximum(j, 0)], ""); P["osc_sep"] = s

    # Milliquas v8
    def mq():
        t = nearest(viz_batch(P, "VII/294", R_MQ, ["Name", "Type", "z", "RAJ2000", "DEJ2000"]), P)
        P["mq_name"] = t["Name"].values; P["mq_type"] = t["Type"].values; P["mq_z"] = t["z"].values; P["mq_sep"] = t["_r"].values
    run_check("mq", mq, P)

    # SIMBAD
    def sb():
        t = simbad_batch(P)
        P["simbad_id"] = t["main_id"].values; P["simbad_otype"] = t["otype"].values; P["simbad_sep"] = t["simbad_sep"].values
    run_check("simbad", sb, P)

    # stars without SIMBAD: VSX (B/vsx/vsx) within 3", and the candidate's own Gaia DR3 astrometry (nearest DR3 source
    # within 1"; parallax or proper motion detected at > 5 sigma -> a Galactic star, not a nucleus)
    def vsx():
        t = nearest(viz_batch(P, "B/vsx/vsx", R_SIMBAD, ["Name", "Type", "RAJ2000", "DEJ2000"]), P)
        P["vsx_name"] = t["Name"].values; P["vsx_type"] = t["Type"].values; P["vsx_sep"] = t["_r"].values
    run_check("vsx", vsx, P)
    def astrom():
        t = nearest(viz_batch(P, "I/355/gaiadr3", 1.0, ["Source", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "RA_ICRS", "DE_ICRS"]), P)
        f = lambda c: pd.to_numeric(t[c], errors="coerce").values
        P["plx_snr"] = f("Plx") / f("e_Plx")
        P["pm_snr"] = np.hypot(f("pmRA") / f("e_pmRA"), f("pmDE") / f("e_pmDE"))
    run_check("astrom", astrom, P)

    # Gaia DR3 bright star (artefact) and galaxy host, through VizieR
    def bright():
        t = viz_batch(P, "I/355/gaiadr3", R_BRIGHT, ["Gmag", "RA_ICRS", "DE_ICRS"], {"Gmag": "<13"})
        t = t.sort_values("Gmag").drop_duplicates("row").set_index("row").reindex(range(len(P)))
        P["bright_g"] = t["Gmag"].values; P["bright_sep"] = t["_r"].values
    run_check("bright", bright, P)
    need_host = P["group"] != "nuclear"
    def host():
        Q = P[need_host]
        t = viz_batch(Q, "I/355/gaiadr3", R_HOST, ["Source", "Gmag", "PGal", "RA_ICRS", "DE_ICRS"], {"PGal": ">=0.5"})
        t = t[t["Source"].astype("int64").values != Q.source_id.values[t["row"].astype(int).values]] if len(t) else t
        t = nearest(t, Q)
        P.loc[need_host, "host_g"] = t["Gmag"].values; P.loc[need_host, "host_sep"] = t["_r"].values
    if need_host.any(): run_check("host", host, P)
    else: P["host_ok"] = True; P["host_g"] = np.nan; P["host_sep"] = np.nan

    # classification of the catalogue checks, then TNS (live cone search, if needed, only for rows still open)
    for c in ("mq_name", "simbad_id", "simbad_otype", "bright_g", "host_sep", "mq_sep", "simbad_sep", "vsx_sep", "plx_snr", "pm_snr"):
        if c not in P: P[c] = np.nan
    oc = P["simbad_otype"].map(otype_class)
    P["simbad_class"] = oc
    known_qso = P.mq_sep.fillna(99) <= R_MQ
    known_sb = oc.isin(["qso", "sn", "star"])
    known_star = P.vsx_sep.notna() | (P.plx_snr.fillna(0) > 5) | (P.pm_snr.fillna(0) > 5)
    artefact = P.bright_g.notna()
    try:
        tns_screen(P, (~known_qso & ~known_sb & ~known_star & ~artefact & (P.osc == "")).values)
    except Exception as e:
        log("tns UNAVAILABLE", type(e).__name__)
        for c, v in (("tns_name", ""), ("tns_sep", np.nan), ("tns_type", ""), ("tns_ok", False), ("tns_source", "none")):
            if c not in P: P[c] = v
    P["tns_ok"] = P["tns_ok"].astype(bool)
    known_tns = (P.tns_sep.fillna(99) <= R_TNS) | (P.osc != "")
    complete = P.tns_ok & P.mq_ok & P.vsx_ok & P.astrom_ok & P.bright_ok      # rows already known need no TNS answer
    P["status"] = np.select([known_tns, known_qso, known_sb, known_star, artefact, ~complete, ~P.simbad_ok],
                            ["known_tns", "known_qso", "known_simbad", "known_star", "artefact", "incomplete", "NEW_nosimbad"], "NEW")
    hosted = P.host_sep.notna()
    galaxy_like = (P.host_sep.fillna(99) <= 1.5) | (pd.to_numeric(P.p_galaxy, errors="coerce").fillna(0) >= 0.5)
    new = P.status.isin(["NEW", "NEW_nosimbad"])
    P["shortlist"] = np.where(P["group"] == "nuclear", new, np.where(P["group"] == "orphan", hosted & new, (galaxy_like | hosted) & new))
    P["tns_within_10"] = P.tns_sep.notna()
    P.to_parquet(os.path.join(a.out, "screen.parquet"))
    cnt = P.groupby(["group", "status"]).size().rename("n").reset_index()
    cnt = pd.concat([cnt, P.groupby("group").agg(n=("source_id", "size")).reset_index().assign(status="ALL"),
                     P.groupby("group").agg(n=("tns_within_10", "sum")).reset_index().assign(status="info_tns_within_10"),
                     P.groupby("group").agg(n=("shortlist", "sum")).reset_index().assign(status="info_shortlist")],
                    ignore_index=True)
    for k in ("mq_ok", "simbad_ok", "vsx_ok", "astrom_ok", "bright_ok", "host_ok"):
        cnt.loc[len(cnt)] = ["*", f"check_failed_{k[:-3]}", int((~P[k].astype(bool)).sum())]
    for k, v in P.tns_source.value_counts().items():
        cnt.loc[len(cnt)] = ["*", f"tns_source_{k}", int(v)]
    cnt.to_csv(os.path.join(a.out, "counts.csv"), index=False)     # aggregate counts only: safe to publish
    log("\n" + cnt.to_string(index=False))


if __name__ == "__main__":
    try:
        main()
    except Exception as e:      # tracebacks can carry data values: log type and code locations only
        import sys, traceback
        log("FATAL", type(e).__name__, [f"{os.path.basename(f.filename)}:{f.lineno}" for f in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
