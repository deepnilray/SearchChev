"""Channel 21, funnel audit step 1 (host and bright-star lookups use gaiadr3.gaia_source on ARI: the DR4 table timed out with 502 on uploaded joins; same galaxies, same classprob column): screen the never-vetted groups (orphan 7,834, rest 22,273, nuclear 1,578) with the
catalogue checks that need no light curve.  Input is sealed (archsn/private/pool.parquet.age); every output is sealed.

Per candidate:
  host   : nearest Gaia DR4 source with classprob_dsc_combmod_galaxy >= 0.5 within 30" (ARI Heidelberg TAP upload),
           its separation and G
  bright : brightest Gaia DR4 source with G < 13 within 60"
  simbad : nearest SIMBAD object within 5" (main_id, otype)
  osc    : Open Supernova Catalog entry within 10" (archsn/osc_positions.csv.gz)
Shortlist rule (frozen here, before results are opened):
  orphan : galaxy host within 30", no bright star, no OSC entry, SIMBAD empty or a galaxy-type object
  rest   : candidate itself is galaxy-like (Gaia galaxy within 1.5") or galaxy host within 30", same exclusions
  nuclear: all kept, as the tidal-disruption / active-galaxy list (no exclusion except bright star)
SIMBAD stellar types (*, V*, EB*, PM*, HMXB, CV*, ...) and known supernovae (SN, SN*) are dropped; AGN/QSO/Sy hosts are
kept and flagged (a supernova can occur in an active galaxy).

usage: python pool_screen.py OUTDIR   (needs env SEARCHCHEV_AGE_KEY)
"""
import os, sys, io, time, gzip, numpy as np, pandas as pd, requests
from astropy.table import Table

OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def unseal(path):
    from pyrage import x25519, decrypt
    k = x25519.Identity.from_str(os.environ["SEARCHCHEV_AGE_KEY"].strip())
    return decrypt(open(path, "rb").read(), [k])

def tap_upload(url, query, tab, name="t", tries=6):
    """Synchronous TAP query with a VOTable upload (pure requests, no pyvo)."""
    buf = io.BytesIO(); Table.from_pandas(tab).write(buf, format="votable"); buf.seek(0)
    for k in range(tries):
        try:
            r = requests.post(url + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query, MAXREC="2000000",
                              UPLOAD=f"{name},param:{name}"), files={name: ("t.xml", buf.getvalue())}, timeout=900)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            log("  tap http", r.status_code)   # never print the body
        except Exception as e:
            log("  tap error", type(e).__name__)
        time.sleep(30 * (k + 1))
    raise RuntimeError("TAP failed: " + url)

ARI = "https://gaia.ari.uni-heidelberg.de/tap"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap"
STELLAR = ("*", "V*", "EB*", "PM*", "HMXB", "LMXB", "CV*", "No*", "WD*", "RR*", "Mi*", "LP*", "C*", "S*", "Y*O",
           "TT*", "Ce*", "s*r", "s*b", "BS*", "RG*", "Pec*", "**", "SB*", "El*", "Er*", "Ro*", "BY*", "RS*", "Fl*",
           "Psr", "Pu*", "BH", "PN", "Star", "EclBin", "Eclipsing binary", "Variable Star", "Cataclysmic Var.", "White Dwarf",
           "Nova", "High-mass X-ray binary", "Low-mass X-ray binary", "Double or multiple star", "High proper-motion Star")

def chunks(df, n):
    for i in range(0, len(df), n): yield df.iloc[i:i + n]

def main():
    P = pd.read_parquet(io.BytesIO(unseal("archsn/private/pool.parquet.age")))
    P["source_id"] = P.source_id.astype("int64")
    log("pool", len(P), P.group.value_counts().to_dict())
    up = P[["source_id", "ra", "dec"]].rename(columns={"source_id": "cid"})
    H, Bs, S = [], [], []
    for i, c in enumerate(chunks(up, 300)):
        H.append(tap_upload(ARI, """SELECT t.cid, g.source_id AS host_id, g.phot_g_mean_mag AS host_g,
            DISTANCE(POINT('ICRS', g.ra, g.dec), POINT('ICRS', t.ra, t.dec))*3600 AS host_sep
            FROM TAP_UPLOAD.t AS t JOIN gaiadr3.gaia_source AS g
            ON 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', t.ra, t.dec, 30.0/3600))
            WHERE g.classprob_dsc_combmod_galaxy >= 0.5 AND g.source_id <> t.cid""", c))
        Bs.append(tap_upload(ARI, """SELECT t.cid, g.phot_g_mean_mag AS bright_g,
            DISTANCE(POINT('ICRS', g.ra, g.dec), POINT('ICRS', t.ra, t.dec))*3600 AS bright_sep
            FROM TAP_UPLOAD.t AS t JOIN gaiadr3.gaia_source AS g
            ON 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', t.ra, t.dec, 60.0/3600))
            WHERE g.phot_g_mean_mag < 13""", c))
        S.append(tap_upload(SIMBAD, """SELECT t.cid, b.main_id, b.otype,
            DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', t.ra, t.dec))*3600 AS simbad_sep
            FROM TAP_UPLOAD.t AS t JOIN basic AS b
            ON 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', t.ra, t.dec, 5.0/3600))""", c))
        log("chunk", i, "done")
    H, Bs, S = [pd.concat(x).astype({"cid": "int64"}) for x in (H, Bs, S)]
    H = H.sort_values("host_sep").drop_duplicates("cid")
    Bs = Bs.sort_values("bright_g").drop_duplicates("cid")
    S = S.sort_values("simbad_sep").drop_duplicates("cid")
    O = pd.read_csv("archsn/osc_positions.csv.gz")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    co = SkyCoord(O.ra.values * u.deg, O.dec.values * u.deg); cp = SkyCoord(P.ra.values * u.deg, P.dec.values * u.deg)
    j, sep, _ = cp.match_to_catalog_sky(co)
    P["osc"] = np.where(sep.arcsec < 10, O.name.values[j], "")
    P = P.merge(H, left_on="source_id", right_on="cid", how="left").drop(columns="cid")
    P = P.merge(Bs, left_on="source_id", right_on="cid", how="left").drop(columns="cid")
    P = P.merge(S, left_on="source_id", right_on="cid", how="left").drop(columns="cid")
    ot = P.otype.fillna("").astype(str).str.strip()
    stellar = (ot.isin(STELLAR) | ot.str.endswith("*") | ot.str.endswith("*?")) & ~ot.isin(("SN*",))
    known_sn = ot.isin(("SN", "SN*", "SuperNova", "Supernova")) | (P.osc != "")
    bright = P.bright_g.notna()
    hosted = P.host_sep.notna()
    galaxy_like = (P.host_sep.fillna(99) <= 1.5) | (pd.to_numeric(P.p_galaxy, errors="coerce").fillna(0) >= 0.5)
    P["agn_host"] = ot.isin(("AGN", "QSO", "Sy", "Sy1", "Sy2", "SyG", "Bla", "BLL", "LIN", "AG?", "Q?", "Bz?", "BL?", "OVV", "Seyfert 1", "Seyfert 2", "Seyfert Galaxy", "Active Galaxy Nucleus", "QSO"))
    keep = np.where(P.group == "nuclear", ~bright,
           np.where(P.group == "orphan", hosted & ~bright & ~stellar & ~known_sn,
                    (galaxy_like | hosted) & ~bright & ~stellar & ~known_sn))
    P["shortlist"] = keep
    P["drop_reason"] = np.select([bright, stellar & (P.group != "nuclear"), known_sn & (P.group != "nuclear"),
                                  ~(hosted | galaxy_like) & (P.group != "nuclear")],
                                 ["bright star <60\"", "SIMBAD stellar", "known SN / OSC", "no Gaia galaxy within 30\""], "")
    P.to_parquet(os.path.join(OUT, "screen.parquet"))
    s = P.groupby("group").agg(n=("source_id", "size"), shortlist=("shortlist", "sum"), hosted=("host_sep", lambda x: x.notna().sum()),
                               bright=("bright_g", lambda x: x.notna().sum()), osc=("osc", lambda x: (x != "").sum()))
    s.to_csv(os.path.join(OUT, "summary_counts.csv"))       # counts only: safe to keep public
    log(s.to_string())

if __name__ == "__main__":
    main()
