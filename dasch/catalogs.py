"""Gaia (ARI TAP, DR4 archive) and VSX (VizieR B/vsx) access, HEALPix helpers."""
import io, os, sys, time
import numpy as np
import pandas as pd
import requests
from astropy_healpix import HEALPix

NSIDE = 64
HP = HEALPix(nside=NSIDE, order="nested")
ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"
VSX = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VSX_MIRRORS = [VSX, "https://vizier.idia.ac.za/viz-bin/asu-tsv"]   # same mirrors as dr4bulk/vsx_fetch.py
G_MIN, G_MAX, G_CTX = 9.0, 14.5, 16.0
_L12 = 2 ** 35   # DR3/DR4 source_id = healpix_level12_nested * 2^35 + ...


def retry(fn, tries=5):
    d = 3
    for k in range(tries):
        try:
            return fn()
        except Exception as e:
            if k == tries - 1: raise
            time.sleep(d); d *= 2


_ARI_DOWN = False


def gaia_pixel(pix, gmax=G_CTX):
    """All Gaia sources G<gmax in a nside=64 nested HEALPix pixel (via source_id range)."""
    lo = int(pix) * 4096 * _L12; hi = (int(pix) + 1) * 4096 * _L12
    q = (f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr4.gaia_source "
         f"WHERE source_id>={lo} AND source_id<{hi} AND phot_g_mean_mag<{gmax}")
    def go():
        r = requests.post(ARI, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q,
                                     "MAXREC": "3000000"}, timeout=600)
        r.raise_for_status()
        return pd.read_csv(io.StringIO(r.text))
    if _ARI_DOWN: return gaia_pixel_bulk(lo, hi, gmax)
    try:
        return retry(go)
    except Exception as e:   # ARI TAP down (HTTP 500 on 11 Dec): same rows from the Gaia DR4 bulk GaiaSource files
        print("ARI TAP failed for pixel", pix, repr(e)[:120], "- using the DR4 bulk GaiaSource files from now on", flush=True)
        globals()["_ARI_DOWN"] = True
        return gaia_pixel_bulk(lo, hi, gmax)


def gaia_pixel_bulk(lo, hi, gmax):
    """Rows lo <= source_id < hi with G < gmax from the DR4 bulk GaiaSource files (reader of ../dr4bulk/dr4bulk.py)."""
    d4 = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dr4bulk"))
    if d4 not in sys.path: sys.path.append(d4)
    import dr4bulk
    cols = ["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe"]
    d = dr4bulk.table_rows("GaiaSource", lo, hi - 1, cols, "")
    d = d[d.phot_g_mean_mag < gmax].drop_duplicates("source_id")
    return d[cols].reset_index(drop=True)


def pixel_with_neighbours(pix):
    nb = HP.neighbours(pix)
    ids = [pix] + [int(x) for x in nb if x >= 0]
    return list(dict.fromkeys(ids))


def gaia_context(pix):
    """Targets (central pixel, 9<=G<=14.5) and context (3x3 block, G<16) tables."""
    parts = []
    for p in pixel_with_neighbours(pix):
        parts.append(gaia_pixel(p).assign(pix=p))
    ctx = pd.concat(parts, ignore_index=True)
    tg = ctx[(ctx.pix == pix) & ctx.phot_g_mean_mag.between(G_MIN, G_MAX)].reset_index(drop=True)
    return tg, ctx


def gaia_v(g, c):
    """V from G and BP-RP (Gaia documentation G-V polynomial)."""
    c = np.asarray(c, float)
    gv = -0.02704 + 0.01424 * c - 0.2156 * c ** 2 + 0.01426 * c ** 3
    return np.asarray(g, float) - gv


def vsx_cone(ra, dec, rad_deg):
    """VSX entries in a cone. Returns DataFrame(Name, ra, dec, Type, vmax, vmin, Period)."""
    def go():
        err = None
        for url in VSX_MIRRORS:
            try:
                r = requests.get(url, params={"-source": "B/vsx/vsx", "-c": f"{ra:.5f} {dec:+.5f}", "-c.rd": f"{rad_deg:.4f}",
                                             "-out": "Name,RAJ2000,DEJ2000,Type,max,l_min,min,Period", "-out.max": "100000"}, timeout=180)
                r.raise_for_status()
                return parse_vsx(r.text)        # raises on a page that is not a VSX table, so the next mirror / retry is tried
            except Exception as e:
                err = e
        raise err
    return retry(go)


def parse_vsx(text):
    """Parse VizieR asu-tsv of B/vsx/vsx -> Name, ra, dec, Type, vmax (mag at maximum), amp (amplitude, mag), Period."""
    empty = pd.DataFrame(columns=["Name", "ra", "dec", "Type", "vmax", "vmin", "amp", "Period"])
    if 'QUERY_STATUS="ERROR"' in text or any(l.startswith("#***") for l in text.splitlines()):
        raise ValueError("VizieR reported an error")   # retried / next mirror, never read as an empty cone
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    if not lines: return empty
    start = next((i for i, l in enumerate(lines) if l.startswith("---") or l.startswith("-")), None)
    head = [h.strip() for h in lines[0].split("\t")]
    missing = {"Name", "RAJ2000", "DEJ2000", "Type", "max", "min", "Period"} - set(head)
    if missing: raise ValueError(f"not a VSX table (missing {sorted(missing)}): {lines[0][:80]!r}")
    rows = [[x.strip() for x in l.split("\t")] for l in lines[(start + 1) if start is not None else 1:]]
    rows = [r for r in rows if len(r) >= len(head)]
    if not rows: return empty
    df = pd.DataFrame(rows, columns=head)
    num = lambda s: pd.to_numeric(s.astype(str).str.extract(r"([-+]?\d+\.?\d*)")[0], errors="coerce")
    vmax = num(df["max"]); vmin = num(df["min"])
    is_amp = df["l_min"].astype(str).str.contains(r"\(") if "l_min" in df else vmin < 5
    amp = np.where(is_amp, vmin, vmin - vmax)
    return pd.DataFrame({"Name": df["Name"], "ra": pd.to_numeric(df["RAJ2000"], errors="coerce"),
                         "dec": pd.to_numeric(df["DEJ2000"], errors="coerce"), "Type": df["Type"],
                         "vmax": vmax, "vmin": vmin, "amp": amp, "Period": num(df["Period"])})
