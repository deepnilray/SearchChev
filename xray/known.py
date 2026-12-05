"""Known compact binaries: Ritter-Kolb (B/cb) and VSX (types UG*, NL*, AM*, DQ*, CV*, ZAND not used) from VizieR (CfA mirror)."""
import io, sys, os, requests, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import retry

V = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _get(params):
    def f():
        r = requests.get(V, params=params, timeout=300); r.raise_for_status()
        L = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
        if len(L) < 3: return pd.DataFrame()
        d = pd.read_csv(io.StringIO("\n".join([L[0]] + L[2:])), sep="\t", dtype=str)
        return d[~d.iloc[:, 0].str.strip().str.startswith("-")]
    return retry(f)


def ritter_kolb():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    d = _get({"-source": "B/cb/cbdata", "-out.max": "unlimited", "-out": "Name,RAJ2000,DEJ2000,Type1,Type2,Orb.Per"})
    c = SkyCoord(d.RAJ2000.str.strip().values, d.DEJ2000.str.strip().values, unit=(u.hourangle, u.deg))
    out = pd.DataFrame(dict(name=d.Name.str.strip(), ra=c.ra.deg, dec=c.dec.deg, otype=d.Type1.str.strip(), period_d=pd.to_numeric(d["Orb.Per"], errors="coerce"), src="RK"))
    return out


def vsx_cv():
    parts = []
    for t in ["UG*", "NL*", "AM", "AM*", "DQ*", "CV*", "ZAND", "N*"]:
        d = _get({"-source": "B/vsx/vsx", "Type": t, "-out.max": "unlimited", "-out": "Name,Type,Period,_RAJ,_DEJ"})
        if d is not None and len(d): parts.append(d)
    d = pd.concat(parts).drop_duplicates("Name")
    return pd.DataFrame(dict(name=d.Name.str.strip(), ra=pd.to_numeric(d._RAJ2000), dec=pd.to_numeric(d._DEJ2000), otype=d.Type.str.strip(),
                             period_d=pd.to_numeric(d.Period, errors="coerce"), src="VSX"))


if __name__ == "__main__":
    out = sys.argv[1]
    K = pd.concat([ritter_kolb(), vsx_cv()], ignore_index=True)
    K.to_csv(os.path.join(out, "known_raw.csv"), index=False); print(K.groupby("src").size(), K.otype.value_counts().head(20))
