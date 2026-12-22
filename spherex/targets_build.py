"""Build the target lists in lists/ from catalogue queries only.

usage: python targets_build.py [search templates ctrl_wdm ctrl_wd pos]
"""
import csv, json, random, re, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from common import vizier, get, move, sep, num

COLS = ["list", "name", "gaia_id", "ra", "dec", "ref_epoch", "pmra", "pmdec",
        "G", "K", "known_B", "class"]
SEED = 20261222


def write(name, rows):
    with open(f"lists/{name}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in COLS} | {"list": name})
    print(name, len(rows), flush=True)


def pmap(fn, items, n=8):
    with ThreadPoolExecutor(n) as ex:
        return list(ex.map(fn, items))


GCOL = "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,RUWE,NSS"


def star(r):
    return dict(id=r["Source"], ra=float(r["RA_ICRS"]), dec=float(r["DE_ICRS"]),
                pmra=num(r["pmRA"], 0.), pmdec=num(r["pmDE"], 0.), G=num(r["Gmag"]),
                ruwe=num(r["RUWE"]), nss=num(r["NSS"], 0.))


def cone(ra, dec, radius_arcsec):
    """Gaia DR3 sources (VizieR I/355) around an ICRS 2016.0 position."""
    return [star(r) for r in vizier("I/355/gaiadr3", empty_ok=True, **{
        "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": f"{radius_arcsec:.1f}", "-out": GCOL,
        "Gmag": "<20.7"})]


def by_id(ids):
    """Gaia DR3 rows for source ids."""
    def one(i):
        r = vizier("I/355/gaiadr3", empty_ok=True, Source=i, **{"-out": GCOL})
        return star(r[0]) if r else None
    return {s["id"]: s for s in pmap(one, ids, 12) if s}


def match(ra, dec, epoch=2000.0, pm=None, radius=4.0):
    """Gaia source at a catalogue position of a given epoch, plus its surroundings.

    The cone is wide so that high proper motion objects are still found."""
    cat = cone(ra, dec, 40.0 if pm is None else 40.0 + np.hypot(*pm) * 16 / 1000)
    best, bd = None, radius
    for s in cat:
        a, d = move(s["ra"], s["dec"], s["pmra"], s["pmdec"], epoch - 2016.0)
        if sep(a, d, ra, dec) < bd:
            best, bd = s, sep(a, d, ra, dec)
    return best, cat


def twomass(ra, dec, radius=3.0):
    """2MASS point sources (VizieR II/246) around a position."""
    return [(float(r["RAJ2000"]), float(r["DEJ2000"]), num(r["Kmag"])) for r in
            vizier("II/246/out", empty_ok=True, **{"-c": f"{ra:.7f} {dec:+.7f}",
                   "-c.rs": str(radius), "-out": "RAJ2000,DEJ2000,Kmag"})]


def kmag(r):
    """2MASS Ks at the Gaia position moved back to 1999.5."""
    a, d = move(float(r["ra"]), float(r["dec"]), num(r["pmra"], 0), num(r["pmdec"], 0),
                1999.5 - float(r["ref_epoch"]))
    m = twomass(a, d)
    if not m:
        return ""
    k = min(m, key=lambda x: sep(x[0], x[1], a, d))[2]
    return "" if np.isnan(k) else f"{k:.3f}"


def rec(name, s, cls, **kw):
    """Row from a Gaia match (epoch 2016.0)."""
    return dict(name=name, gaia_id=s["id"], ra=f"{s['ra']:.8f}", dec=f"{s['dec']:.8f}",
                ref_epoch="2016.0", pmra=f"{s['pmra']:.3f}", pmdec=f"{s['pmdec']:.3f}",
                G=f"{s['G']:.3f}", **{"class": cls}, **kw)


def add_k(rows):
    for r, k in zip(rows, pmap(kmag, rows, 8)):
        r["K"] = k


def ids_search():
    return [r["GaiaDR3"] for r in vizier("J/A+A/707/A268/wdw7", **{"-out": "GaiaDR3"})]


def build_search():
    cat = vizier("J/A+A/707/A268/wdw7", **{"-out": "GaiaDR3,RA_ICRS,DE_ICRS,Gmag"})
    g = by_id([r["GaiaDR3"] for r in cat])
    rows = []
    for r in cat:
        s = g.get(r["GaiaDR3"])
        rows.append(dict(name=f"Gaia DR3 {r['GaiaDR3']}", gaia_id=r["GaiaDR3"],
                         ra=r["RA_ICRS"], dec=r["DE_ICRS"], ref_epoch="2016.0",
                         pmra=s["pmra"] if s else 0, pmdec=s["pmdec"] if s else 0,
                         G=r["Gmag"], **{"class": "wd_irx"}))
    print("search: ids without Gaia row:", sum(r["GaiaDR3"] not in g for r in cat))
    add_k(rows)
    write("search", rows)


def radec(r):
    """J2000 position from the computed VizieR columns, whichever name they carry."""
    return (float(r.get("_RAJ2000") or r["_RA"]), float(r.get("_DEJ2000") or r["_DE"]))


def magnetic_positions():
    """Positions of catalogued magnetic WDs and magnetic CVs, to keep out of controls."""
    out = [(float(r["_RA"]), float(r["_DE"])) for r in
           vizier("J/A+A/506/1341/table3", **{"-out": "MWD,_RA,_DE"})]
    for r in vizier("B/cb/cbdata", **{"-out": "Name,_RA,_DE,Type1,Type2,Type3,Type4"}):
        if {"AM", "IP", "DQ"} & {r["Type1"], r["Type2"], r["Type3"], r["Type4"]}:
            out.append(radec(r))
    return np.array(out)


def build_templates():
    """Single M0-M9 (West+2011), L0-L8 and T (Best+2021)."""
    random.seed(SEED)
    rows, used = [], set()

    def isolated(cat, me):
        for s in cat:
            if s["id"] != me["id"]:
                if sep(s["ra"], s["dec"], me["ra"], me["dec"]) < 15:
                    return False
        return True

    def m_dwarfs(sub, krange, want):
        cat = vizier("J/AJ/141/97/catalog", empty_ok=True, SpT=str(sub), Kmag=krange, WDM="0",
                     **{"-out": "RAJ2000,DEJ2000,SpT,Kmag,SimbadName", "-sort": "Kmag"})
        got = 0
        for r in cat[:120]:
            ra, dec = float(r["RAJ2000"]), float(r["DEJ2000"])
            me, near = match(ra, dec, 2003.0)
            if not me or me["id"] in used or me["nss"] or not 0 < me["ruwe"] < 1.4:
                continue
            if not isolated(near, me):
                continue
            used.add(me["id"])
            rows.append(rec(r["SimbadName"] or f"Gaia DR3 {me['id']}", me, f"M{sub}",
                            K=r["Kmag"]))
            got += 1
            if got == want:
                break
        return got

    for sub in range(10):
        got = 0
        # the second range is only used where the first leaves fewer than two templates
        for krange in ("8.8..11.5", "11.5..12.3"):
            if got >= 2:
                break
            got += m_dwarfs(sub, krange, 3 - got if got == 0 else 2 - got)
        print(f"M{sub}: {got} templates", flush=True)

    best = vizier("J/AJ/161/42/table1", **{"-out": "Object,SpT-opt,SpT-nir,Flag,Kmag,_RA,_DE"})
    per = {}
    for r in sorted(best, key=lambda r: num(r["Kmag"], 99)):
        sp = r["SpT-opt"] if re.match(r"[LT]\d", r["SpT-opt"]) else r["SpT-nir"]
        m = re.match(r"([LT])(\d)(\.\d)?", sp)
        k = num(r["Kmag"], 99)
        if not m or r["Flag"] or "+" in sp or k > 14.3:
            continue
        key = m[1] + m[2]
        if per.get(key, 0) >= 2:
            continue
        nm = r["Object"]
        try:
            t = get("https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SA?"
                    + nm.replace(" ", "%20").replace("+", "%2B")).text
        except IOError:
            continue
        j = re.search(r"^%J (\S+) (\S+)", t, re.M)
        p = re.search(r"^%P (\S+) (\S+)", t, re.M)
        if not j or not p:
            print("skip (sesame gives no position or pm):", nm)
            continue
        ra, dec, pm = float(j[1]), float(j[2]), (float(p[1]), float(p[2]))
        a, d = move(ra, dec, *pm, 16.0)
        near = cone(a, d, 25.0)
        others = [s for s in near if sep(s["ra"], s["dec"], a, d) > 3]
        if any(sep(s["ra"], s["dec"], a, d) < 15 for s in others):
            continue
        per[key] = per.get(key, 0) + 1
        me = [s for s in near if sep(s["ra"], s["dec"], a, d) <= 3]
        rows.append(dict(name=nm, gaia_id=me[0]["id"] if me else "", ra=f"{a:.8f}",
                         dec=f"{d:.8f}", ref_epoch="2016.0", pmra=f"{pm[0]:.3f}",
                         pmdec=f"{pm[1]:.3f}", G=f"{me[0]['G']:.3f}" if me else "",
                         K=r["Kmag"], **{"class": key}))
    print("L/T per subtype:", dict(sorted(per.items())))
    write("templates", rows)


def build_ctrl_wdm(n=80):
    """WD+M dwarf pairs (Rebassa-Mansergas+2016) with 2MASS Ks<14.5."""
    random.seed(SEED)
    mag = magnetic_positions()
    cat = vizier("J/MNRAS/458/3808/tables1", **{"-out": "SDSS,RAJ2000,DEJ2000"})
    random.shuffle(cat)

    def one(r):
        ra, dec = float(r["RAJ2000"]), float(r["DEJ2000"])
        m = twomass(ra, dec)
        if not m or not m[0][2] < 14.5:
            return None
        if sep(mag[:, 0], mag[:, 1], ra, dec).min() < 10:
            return None
        me, _ = match(ra, dec, 2005.0)
        if not me:
            return None
        return rec("SDSS J" + r["SDSS"].lstrip("J"), me, "wd+m", K=m[0][2])

    rows = []
    for i in range(0, len(cat), 64):
        rows += [x for x in pmap(one, cat[i:i+64]) if x]
        if len(rows) >= n:
            break
    print("ctrl_wdm from DR9-12:", len(rows[:n]))
    if len(rows) < n:
        # shortfall: the earlier DR7 table of the same authors, same 2MASS cut
        old = vizier("J/MNRAS/402/620/table5", Kmag="<14.6", **{"-out": "SDSS,RAJ2000,DEJ2000"})
        have = {r["gaia_id"] for r in rows}
        random.shuffle(old)
        for i in range(0, len(old), 32):
            rows += [x for x in pmap(one, old[i:i+32]) if x and x["gaia_id"] not in have]
            have = {r["gaia_id"] for r in rows}
            if len(rows) >= n:
                break
    write("ctrl_wdm", rows[:n])


def build_ctrl_wd(n=80):
    """Spectroscopic DA within 40 pc (O'Brien+2024), no IR excess, G matched to search."""
    random.seed(SEED)
    excl = set(ids_search())
    mag = magnetic_positions()
    obr = vizier("J/MNRAS/527/8687/tablea1", **{"-out": "GaiaDR3,RA_ICRS,DE_ICRS,SpType,Simbad,Name"})
    wide = vizier("J/MNRAS/527/8687/tablea6", **{"-out": "GaiaDR3-Id1,GaiaDR3-Id2,GaiaDR3-Id3"})
    excl |= {v for r in wide for v in r.values()}
    da = [r for r in obr if r["SpType"] in ("DA", "DAZ") and r["GaiaDR3"] not in excl
          and sep(mag[:, 0], mag[:, 1], float(r["RA_ICRS"]), float(r["DE_ICRS"])).min() > 10]
    g = by_id([r["GaiaDR3"] for r in da])
    pool = [(r, g[r["GaiaDR3"]]) for r in da if r["GaiaDR3"] in g]
    pool = [(r, s) for r, s in pool if 14 <= s["G"] < 18]
    want = np.histogram([float(r["G"]) for r in csv.DictReader(open("lists/search.csv"))],
                        bins=[14, 15, 16, 17, 18])[0]
    want = np.floor(want * n / want.sum()).astype(int)
    random.shuffle(pool)
    bins = [[p for p in pool if 14 + b <= p[1]["G"] < 15 + b] for b in range(4)]
    take = []
    for b in range(4):
        take += bins[b][:want[b]]
    rest = [p for p in pool if p not in take]
    # shortfall is filled from the faintest stars left, to stay close to the search list
    rest.sort(key=lambda p: -p[1]["G"])
    print("ctrl_wd wanted per mag bin", want.tolist(), "available", [len(b) for b in bins])
    take += rest[:n - len(take)]
    rows = [rec(r["Name"], s, r["SpType"]) for r, s in take]
    add_k(rows)
    write("ctrl_wd", rows)


def build_pos(nmax=60):
    """Pilot magnetic systems plus AM-type systems of B/cb with Gaia G<19."""
    rows, seen = [], set()
    pilot = [t for t in json.load(open("targets.json")) if t["g"] == "mag"]
    ids = []
    for t in pilot:
        a, d = move(t["ra"], t["dec"], t["pmra"], t["pmdec"], 16.0)
        me = min(cone(a, d, 5.0), key=lambda s: sep(s["ra"], s["dec"], a, d), default=None)
        if not me:
            print("pilot star without Gaia match:", t["name"])
            continue
        ids.append(me["id"])
        seen.add(me["id"])
        rows.append(rec(t["name"], me, "pilot_mag", K=t["K"] or ""))
    cb = vizier("B/cb/cbdata", **{"-out": "Name,_RA,_DE,Type1,Type2,Type3,Type4,u_Type2"})
    am = [r for r in cb if "AM" in (r["Type1"], r["Type2"], r["Type3"], r["Type4"])]

    def one(r):
        me, _ = match(*radec(r), 2000.0, radius=3.0)
        return (r["Name"], me)

    new = []
    for name, me in pmap(one, am):
        if me and me["G"] < 19 and me["id"] not in seen:
            seen.add(me["id"])
            new.append(rec(name, me, "AM"))
    print("AM entries", len(am), "new with Gaia G<19:", len(new))
    new.sort(key=lambda r: float(r["G"]))
    new = new[:nmax]
    add_k(new)
    write("pos", rows + new)


if __name__ == "__main__":
    for s in sys.argv[1:] or ["search", "templates", "ctrl_wdm", "ctrl_wd", "pos"]:
        globals()["build_" + s]()
