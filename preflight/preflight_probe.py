"""Preflight probe for five discovery routes (read-only queries to public archives).
Prints a short report per route. No candidate data, no secrets."""
import csv, io, traceback, urllib.error, urllib.parse, urllib.request

def get(url, data=None, timeout=90):
    if data is not None:
        data = urllib.parse.urlencode(data).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "preflight-probe/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"{e.code} {e.read().decode('utf-8', 'replace')[:600]}")

def tap_sync(base, query, timeout=90):
    return get(base + "/sync", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}, timeout)

def run(label, fn):
    try:
        out = fn()
        if out is not None:
            print(label, "->", str(out)[:1500], flush=True)
    except Exception as e:
        print(label, "FAILED:", repr(e)[:600], flush=True)

def section(name, fn):
    print(f"\n===== {name} =====", flush=True)
    try:
        fn()
    except Exception as e:
        print("SECTION FAILED:", repr(e)[:400]); traceback.print_exc(limit=1)

def gaia():
    b = "https://gea.esac.esa.int/tap-server/tap"
    for q in ["SELECT schema_name, table_name FROM tap_schema.tables WHERE table_name LIKE '%unsupervised%'",
              "SELECT TOP 40 column_name FROM tap_schema.columns WHERE table_name LIKE '%vari_unsupervised%'",
              "SELECT TOP 2 * FROM gaiadr4.vari_unsupervised",
              "SELECT COUNT(*) AS n FROM gaiadr4.vari_unsupervised WHERE source_id < 10000000000000000"]:
        run(q[:70], lambda q=q: tap_sync(b, q))

def heasarc():
    b = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap"
    run("tables", lambda: tap_sync(b, "SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE '%suss%' OR table_name LIKE '%uvot%'"))
    for t in ("xmmomsuss", "uvotssc"):
        run(t + " columns", lambda t=t: tap_sync(b, f"SELECT TOP 60 column_name FROM tap_schema.columns WHERE table_name LIKE '%{t}'"))
        run(t + " rows", lambda t=t: tap_sync(b, f"SELECT COUNT(*) AS n FROM {t}"))

def mast_jwst_gs():
    from astroquery.mast import Observations
    for pid in ("1366", "2732", "1345"):
        def one(pid=pid):
            obs = Observations.query_criteria(obs_collection="JWST", proposal_id=pid)
            print("program", pid, "observations:", len(obs))
            if len(obs) == 0:
                return
            sel = obs[obs["calib_level"] <= 2][:3] if "calib_level" in obs.colnames else obs[:3]
            if len(sel) == 0:
                sel = obs[:3]
            prods = Observations.get_product_list(sel)
            names = [str(n) for n in prods["productFilename"]]
            gs = [i for i, n in enumerate(names) if "_gs-" in n]
            print("  products:", len(names), "guide-star products:", len(gs))
            print("  subgroups:", sorted(set(str(x) for x in prods["productSubGroupDescription"]))[:40])
            for i in gs[:4]:
                p = prods[i]
                print("   ", p["productFilename"], p["dataRights"], p["size"] if "size" in prods.colnames else "")
        run("program " + pid, one)

def cheops():
    def dace():
        from dace_query.cheops import Cheops
        r = Cheops.query_database(limit=3, output_format="dict")
        print("DACE CHEOPS columns:", list(r.keys())[:60])
        for k in ("obj_id_catname", "file_key", "obs_total_exptime", "data_arch_rev", "status_published"):
            if k in r:
                print(" ", k, r[k][:3])
    run("dace_query", dace)
    run("cheops-archive host", lambda: get("https://cheops-archive.astro.unige.ch/", timeout=60)[:200].replace("\n", " "))

def ztf_uranus():
    pts = {"L4_a": (120.0, 20.6), "L4_b": (110.0, 22.0), "L5_a": (358.2, -0.8), "L5_b": (8.0, 3.5)}
    for name, (ra, dec) in pts.items():
        def one(name=name, ra=ra, dec=dec):
            txt = get(f"https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS={ra},{dec}&ct=csv")
            rows = list(csv.reader(io.StringIO(txt)))
            if not rows:
                print(name, "empty"); return
            hdr, body = rows[0], [r for r in rows[1:] if r]
            jds = []
            if "obsjd" in hdr:
                k = hdr.index("obsjd")
                for r in body:
                    try: jds.append(float(r[k]))
                    except (ValueError, IndexError): pass
            jds.sort()
            print(name, "exposures:", len(body), "JD range:", (jds[0], jds[-1]) if jds else None)
        run(name, one)

for name, fn in [("1 Gaia DR4 vari_unsupervised", gaia), ("2 HEASARC XMM-OM SUSS / Swift UVOTSSC", heasarc),
                 ("3 CHEOPS archive", cheops), ("4 MAST JWST guide-star products", mast_jwst_gs),
                 ("5 ZTF coverage of Uranus Trojan zones", ztf_uranus)]:
    section(name, fn)
