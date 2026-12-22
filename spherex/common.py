"""Network helpers shared by the pipeline: VizieR, IRSA TAP, retries."""
import csv, time, requests
import numpy as np

S = requests.Session()
S.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=50))
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def get(url, tries=5, ok=lambda r: True, **kw):
    """GET with retries; raises IOError (message has no parameters) if all fail."""
    kw.setdefault("timeout", 120)
    last = "?"
    for a in range(tries):
        try:
            r = S.get(url, **kw)
            if r.status_code == 200 and ok(r):
                return r
            last = f"HTTP {r.status_code}"
        except Exception as e:
            last = type(e).__name__
        time.sleep(3 * (a + 1))
    raise IOError(f"request failed after {tries} tries ({last})")


def vizier(source, empty_ok=False, **params):
    """Rows of one VizieR table as dicts. Fails unless the reply is a real table."""
    p = {"-source": source, "-out.max": "100000", **params}
    r = get(VIZ, params=p, ok=lambda r: "#RESOURCE=" in r.text or (empty_ok and "#INFO" in r.text
                                                                  and "Error=" not in r.text))
    lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
    if len(lines) < 4:
        if empty_ok:
            return []
        raise IOError(f"VizieR {source}: no data rows")
    head = lines[0].split("\t")
    return [dict(zip(head, [v.strip() for v in l.split("\t")])) for l in lines[3:]]


def tap(query):
    """IRSA TAP query -> list of dicts."""
    r = get(TAP, params=dict(QUERY=query, FORMAT="csv"), ok=lambda r: "<" not in r.text[:5])
    return list(csv.DictReader(r.text.splitlines()))


def num(v, d=np.nan):
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def move(ra, dec, pmra, pmdec, dt):
    """Apply proper motion (mas/yr) over dt years; accepts arrays."""
    return ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt / 3.6e6


def sep(ra1, dec1, ra2, dec2):
    """Separation in arcsec (small angles)."""
    dra = (np.asarray(ra1) - ra2 + 180) % 360 - 180
    return np.hypot(dra * np.cos(np.radians(dec2)), np.asarray(dec1) - dec2) * 3600



def cone_vizier(ra, dec, radius_arcsec):
    """Gaia DR3 cone from VizieR, used when IRSA TAP fails."""
    rows = vizier("I/355/gaiadr3", empty_ok=True, **{
        "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": f"{radius_arcsec:.1f}", "Gmag": "<20.7",
        "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag"})
    return [dict(id=r["Source"], ra=float(r["RA_ICRS"]), dec=float(r["DE_ICRS"]),
                 pmra=num(r["pmRA"], 0.), pmdec=num(r["pmDE"], 0.), G=num(r["Gmag"]))
            for r in rows]
