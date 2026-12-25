"""Preflight probe, round 2: HEASARC UV tables (VOTable), JWST guide-star products, CHEOPS image products.
Read-only, small queries, no secrets."""
import io, urllib.error, urllib.parse, urllib.request

def get(url, data=None, timeout=90):
    if data is not None:
        data = urllib.parse.urlencode(data).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "preflight-probe/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read()
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"{e.code} {e.read().decode('utf-8', 'replace')[:600]}")

def run(label, fn):
    try:
        out = fn()
        if out is not None:
            print(label, "->", str(out)[:2500], flush=True)
    except Exception as e:
        print(label, "FAILED:", repr(e)[:600], flush=True)

def heasarc_q(query):
    from astropy.io.votable import parse_single_table
    raw = get("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
              {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "MAXREC": "200", "QUERY": query})
    try:
        return parse_single_table(io.BytesIO(raw)).to_table()
    except Exception:
        return raw[:800].decode("utf-8", "replace")

print("\n===== 2 HEASARC XMM-OM SUSS / Swift UVOTSSC =====", flush=True)
run("tables", lambda: heasarc_q("SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE '%suss%' OR table_name LIKE '%uvot%'"))
for t in ("xmmomsuss", "uvotssc"):
    run(t + " columns", lambda t=t: list(heasarc_q(f"SELECT TOP 80 column_name FROM tap_schema.columns WHERE table_name LIKE '%{t}'")["column_name"]))
    run(t + " rows", lambda t=t: heasarc_q(f"SELECT COUNT(*) AS n FROM {t}"))

print("\n===== 4 MAST JWST guide-star products =====", flush=True)
def jwst(pid):
    from astroquery.mast import Mast, Observations
    try:
        t = Mast.mast_query("Mast.Jwst.Filtered.GuideStar", program=int(pid), columns="*")
        print("  GuideStar service rows:", len(t), t.colnames[:30]); print(t[:3])
    except Exception as e:
        print("  GuideStar service FAILED:", repr(e)[:400])
    obs = Observations.query_criteria(obs_collection="JWST", proposal_id=pid)
    print("program", pid, "observations:", len(obs), flush=True)
    if len(obs) == 0:
        return
    prods = Observations.get_product_list(obs[:20])
    sub = [str(s) for s in prods["productSubGroupDescription"]]
    gs = [i for i, s in enumerate(sub) if s.upper().startswith("GS")]
    print("  products:", len(prods), "GS products:", len(gs), "GS subgroups:", sorted(set(sub[i] for i in gs)))
    for i in gs[:4]:
        p = prods[i]
        print("   ", p["productFilename"], p["dataRights"], p["size"] if "size" in prods.colnames else "")
for pid in ("1534", "1803", "1366"):
    run("program " + pid, lambda pid=pid: jwst(pid))

print("\n===== 3 CHEOPS image products (public mode) =====", flush=True)
def cheops():
    from dace_query.cheops import Cheops
    r = Cheops.query_database(limit=2, output_format="dict")
    print("keys:", list(r.keys()))
    fk = r["file_key"][0]
    print("visit", fk, flush=True)
    lst = Cheops.list_data_product(visit_filter={"file_key": {"equal": [fk]}}, output_format="dict")
    print("product keys:", list(lst.keys()) if isinstance(lst, dict) else type(lst))
    print("data products:", str(lst)[:2000])
run("cheops list", cheops)
