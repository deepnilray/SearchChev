"""Phase 1 target lists (literature reproduction), built on GitHub Actions from VizieR.
  kic8462852   Boyajian's star
  kepler_lund  KIC stars within 100 K, 5 % radius and 10 % log g of KIC 8462852 (Lund et al. 2016 / Hippke et al. 2016 sec. 3.2)
  kepler_hip   KIC stars within 3 deg, Kp 11.5-12.2, log g 3.8-4.2, Teff 6700-6900 (Hippke et al. 2016 sec. 3.3)
  tycho_f3     Tycho-2 Spectral Type Catalogue (III/231) F3 IV, F3 V and F3 without class, |b| >= 30 deg (Lund et al. 2016)
Usage: python samples.py OUT.csv [--probe]"""
import re, sys, argparse
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from common import vizier, tap, TAPVIZ, col, KIC8462852

TEFF0, R0, LOGG0 = 6584.0, 1.699, 4.124


def kic_rows(teff_lo, teff_hi):
    # KIC has 13 M rows and Teff is not indexed: the asu-tsv service returns no rows, so use TAPVizieR (ADQL)
    d = tap(f'SELECT * FROM "V/133/kic" WHERE Teff BETWEEN {teff_lo} AND {teff_hi}', services=TAPVIZ, timeout=900,
            maxrec=3_000_000)
    print("KIC columns:", list(d.columns), len(d), "rows", flush=True)
    out = pd.DataFrame(dict(name="KIC" + d[col(d, "KIC")].astype(int).astype(str), ra=d[col(d, "RAJ2000", "_RAJ2000")],
                            dec=d[col(d, "DEJ2000", "_DEJ2000")], mag=d[col(d, "kepmag", "Kpmag", "KPmag", "kmag")],
                            teff=d[col(d, "Teff")], logg=d[col(d, "log(g)", "logg", "log_g_")], rad=d[col(d, "R", "Rad", "R_")]))
    return out.dropna(subset=["ra", "dec"])


def f3_class_ok(sp):
    """F3 with luminosity class IV, V, IV-V/IV/V, or no class (Lund et al. 2016)."""
    s = str(sp).replace(" ", "")
    m = re.match(r"^F3(\.0)?(?P<lc>[IV/\-]*)(?P<rest>.*)$", s)
    if not m: return False
    lc = m.group("lc")
    if lc == "": return not re.match(r"^[IV]", m.group("rest"))
    return lc in ("IV", "V", "IV-V", "IV/V")


def tyc_norm(x):
    """'6727 00524 1', '6727-524-1' -> 'TYC6727-524-1' (the naming used in model.py for Lund et al. Table 1)."""
    p = re.findall(r"\d+", str(x))
    return f"TYC{int(p[0])}-{int(p[1])}-{int(p[2])}" if len(p) >= 3 else "TYC" + str(x).replace(" ", "")


def tycho_f3():
    d = vizier("III/231/cat", {"SpType": "F3*"})
    sp = d[col(d, "SpType", "Sp")]
    d = d[sp.map(f3_class_ok)]
    ra = d[col(d, "RAJ2000", "_RAJ2000", "RA(ICRS)", "RAdeg")]; de = d[col(d, "DEJ2000", "_DEJ2000", "DE(ICRS)", "DEdeg")]
    if "TYC2" in d.columns: tyc = d["TYC1"].astype(int).astype(str) + " " + d["TYC2"].astype(int).astype(str) + " " + d["TYC3"].astype(int).astype(str)
    else: tyc = d[col(d, "TYC", "Tycho", "TYC1")].astype(str)
    tyc = tyc.map(tyc_norm)
    vt = d[col(d, "VTmag", "Vmag")] if any(c.lower() in ("vtmag", "vmag") for c in d.columns) else np.nan
    out = pd.DataFrame(dict(name=tyc.values, ra=ra.values, dec=de.values, mag=np.asarray(vt, float),
                            sptype=d[col(d, "SpType", "Sp")].values))
    b = SkyCoord(out.ra.values * u.deg, out.dec.values * u.deg).galactic.b.deg
    return out[np.abs(b) >= 30].reset_index(drop=True)


def assign_shards(T, nshard):
    """Kepler-field targets share comparison stars, so they stay in shard 0; Tycho targets (sorted by RA) fill the shards
    to equal estimated cost (light-curve downloads: ~6 per Kepler target after overlap, ~20 per Tycho target)."""
    T = T.copy(); kep = T["sample"] != "tycho_f3"
    cost = np.where(kep, 6.0, 20.0); T["shard"] = -1; T.loc[kep, "shard"] = 0
    load = np.zeros(nshard); load[0] = cost[kep].sum()
    ty = T[~kep].sort_values("ra").index
    per = (cost.sum()) / nshard
    s = 0
    for i in ty:
        while s < nshard - 1 and load[s] >= per: s += 1
        T.loc[i, "shard"] = s; load[s] += 20.0
    return T


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--probe", action="store_true")
    a = ap.parse_args()
    errs = []
    try:
        if errs: raise errs[0]
    except Exception as e:
        errs.append(e); print("Tycho F3 sample failed:", repr(e)[:1500], flush=True)
    k1 = kic_rows(6484, 6684)
    lund = k1[(k1.rad.between(0.95 * R0, 1.05 * R0)) & (k1.logg.between(0.9 * LOGG0, 1.1 * LOGG0))].copy()
    lund["sample"] = "kepler_lund"
    k2 = kic_rows(6700, 6900)
    sep = SkyCoord(k2.ra.values * u.deg, k2.dec.values * u.deg).separation(
        SkyCoord(KIC8462852["ra"] * u.deg, KIC8462852["dec"] * u.deg)).deg
    hip = k2[(sep < 3) & k2.mag.between(11.5, 12.2) & k2.logg.between(3.8, 4.2)].copy(); hip["sample"] = "kepler_hip"
    if errs: raise errs[0]
    kic = pd.DataFrame([dict(KIC8462852, sample="kic8462852")])
    lund = lund[lund.name != "KIC8462852"]; hip = hip[hip.name != "KIC8462852"]
    allt = pd.concat([kic, lund, hip, ty], ignore_index=True)
    allt = allt.drop_duplicates("name").reset_index(drop=True)
    print({s: int((allt["sample"] == s).sum()) for s in allt["sample"].unique()}, flush=True)
    if a.probe:
        allt = pd.concat([allt[allt["sample"] == s].head(n) for s, n in
                          [("kic8462852", 1), ("kepler_lund", 4), ("kepler_hip", 2), ("tycho_f3", 5)]], ignore_index=True)
    allt = assign_shards(allt, 2)
    allt[["name", "sample", "shard", "ra", "dec", "mag"] + [c for c in ["teff", "logg", "rad", "sptype"] if c in allt]].to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
