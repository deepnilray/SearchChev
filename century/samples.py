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
import io
import requests
from common import vizier, col, retry, UA, KIC8462852

TEFF0, R0, LOGG0 = 6584.0, 1.699, 4.124
N_TYCHO = 971
NSHARD = 4          # run 2 at a time (max-parallel 2)


MAST_KIC = "https://archive.stsci.edu/kepler/kic10/search.php"
KIC_COLS = "kic_kepler_id,kic_degree_ra,kic_dec,kic_kepmag,kic_gmag,kic_teff,kic_logg,kic_radius"


def _kic_mast(teff_lo, teff_hi):
    """Original KIC (Brown et al. 2011) from the MAST kic10 search, CSV."""
    def go():
        r = requests.get(MAST_KIC, timeout=900, headers=UA, params={
            "action": "Search", "kic_teff": f"{teff_lo}..{teff_hi}", "outputformat": "CSV", "max_records": "2000000",
            "selectedColumnsCsv": KIC_COLS, "coordformat": "dec", "verb": "3"})
        r.raise_for_status()
        if r.text.lstrip().startswith("<"): raise ValueError("MAST answered HTML: " + r.text[:300])
        d = pd.read_csv(io.StringIO(r.text), dtype=str)
        d.columns = [c.strip() for c in d.columns]
        d = d.apply(lambda x: pd.to_numeric(x.str.strip(), errors="coerce"))
        idc = [c for c in d.columns if "kepler" in c.lower() and "id" in c.lower()] or [d.columns[0]]
        d = d[d[idc[0]].notna()]                        # MAST CSV has a second line of data types
        if d.empty: raise ValueError("MAST returned no rows: " + r.text[:300])
        ren = {}
        for c in d.columns:
            lc = c.lower()
            for key, new in (("gmag", "gmag"), ("g mag", "gmag"), ("kepler_id", "KIC"), ("kepler id", "KIC"), ("ra", "RAJ2000"), ("dec", "DEJ2000"),
                             ("kepmag", "kepmag"), ("kepler mag", "kepmag"), ("teff", "Teff"), ("logg", "logg"), ("log g", "logg"),
                             ("radius", "R")):
                if key in lc and new not in ren.values():
                    if key == "ra" and ("radius" in lc or "dec" in lc): continue
                    ren[c] = new; break
        return d.rename(columns=ren)
    return retry(go, tries=3)


def _kic_vizier_tiles(teff_lo, teff_hi):
    """Fallback: VizieR V/133/kic in 2 x 2 deg boxes over the KIC area (a whole-catalogue Teff scan returns no rows)."""
    parts = []
    for ra in np.arange(280.0, 302.0, 2.0):
        for de in np.arange(36.0, 53.0, 2.0):
            d = vizier("V/133/kic", {"-c": f"{ra:.1f} {de:+.1f}", "-c.bd": "2.0", "Teff": f"{teff_lo}..{teff_hi}"},
                       allow_empty=True)
            if len(d): parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    return d.drop_duplicates(col(d, "KIC"))


def kic_rows(teff_lo, teff_hi):
    try:
        d = _kic_mast(teff_lo, teff_hi); src = "MAST kic10"
    except Exception as e:
        print("MAST KIC failed:", repr(e)[:500], "- VizieR tiles instead", flush=True)
        d = _kic_vizier_tiles(teff_lo, teff_hi); src = "VizieR V/133/kic tiles"
    print(f"KIC {teff_lo}-{teff_hi} K from {src}: {len(d)} rows, columns {list(d.columns)}", flush=True)
    out = pd.DataFrame(dict(name="KIC" + d[col(d, "KIC")].astype(int).astype(str), ra=d[col(d, "RAJ2000", "_RAJ2000")],
                            dec=d[col(d, "DEJ2000", "_DEJ2000")], mag=d[col(d, "kepmag", "Kpmag", "KPmag", "kmag")],
                            teff=d[col(d, "Teff")], logg=d[col(d, "log(g)", "logg")], rad=d[col(d, "R", "Rad")],
                            gmag=d[col(d, "gmag", "gmag_")] if any(c.lower() == "gmag" for c in d.columns) else np.nan))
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
    d = vizier("III/231", {"SpType": "F3*"})
    print("III/231 columns:", list(d.columns), len(d), "rows", flush=True)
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
        ty = tycho_f3(); ty["sample"] = "tycho_f3"
    except Exception as e:
        errs.append(e); print("Tycho F3 sample failed:", repr(e)[:1500], flush=True)
    k1 = kic_rows(6484, 6684)
    lund = k1[(k1.rad.between(0.95 * R0, 1.05 * R0)) & (k1.logg.between(0.9 * LOGG0, 1.1 * LOGG0))].copy()
    # Hippke et al. 2016 sec. 3.2 used the same cuts with 9 < g < 14 (513 stars); Lund et al. got 559 light curves
    gm = lund.gmag if lund.gmag.notna().any() else lund.mag + 0.3
    lund = lund[gm.between(9.0, 14.0)].copy()
    lund["sample"] = "kepler_lund"
    k2 = kic_rows(6700, 6900)
    sep = SkyCoord(k2.ra.values * u.deg, k2.dec.values * u.deg).separation(
        SkyCoord(KIC8462852["ra"] * u.deg, KIC8462852["dec"] * u.deg)).deg
    hip = k2[(sep < 3) & k2.mag.between(11.5, 12.2) & k2.logg.between(3.8, 4.2)].copy(); hip["sample"] = "kepler_hip"
    print("kepler_hip funnel: within 3 deg", int((sep < 3).sum()), "| + Kp 11.5-12.2", int(((sep < 3) & k2.mag.between(11.5, 12.2)).sum()),
          "| + logg 3.8-4.2", len(hip), flush=True)
    if errs: raise errs[0]
    if len(ty) > N_TYCHO:   # DASCH now covers more sky than in 2016: a fixed random subset of Lund et al.'s size (971)
        print(f"tycho_f3: {len(ty)} stars, keeping a fixed random {N_TYCHO}", flush=True)
        ty = ty.sample(N_TYCHO, random_state=971).reset_index(drop=True)
    kic = pd.DataFrame([dict(KIC8462852, sample="kic8462852")])
    lund = lund[lund.name != "KIC8462852"]; hip = hip[hip.name != "KIC8462852"]
    allt = pd.concat([kic, lund, hip, ty], ignore_index=True)
    allt = allt.drop_duplicates("name").reset_index(drop=True)
    print({s: int((allt["sample"] == s).sum()) for s in allt["sample"].unique()}, flush=True)
    if a.probe:
        allt = pd.concat([allt[allt["sample"] == s].head(n) for s, n in
                          [("kic8462852", 1), ("kepler_lund", 4), ("kepler_hip", 2), ("tycho_f3", 5)]], ignore_index=True)
    allt = assign_shards(allt, NSHARD)
    allt[["name", "sample", "shard", "ra", "dec", "mag"] + [c for c in ["teff", "logg", "rad", "sptype"] if c in allt]].to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
