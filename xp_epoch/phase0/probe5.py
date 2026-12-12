"""Phase 1 prep probe (read-only): column names needed by the pilot, and the Be-star source list.
  python -u probe5.py > probe5_report.txt"""
import time, sys, io, csv, traceback
import requests

TAP = "https://gea.esac.esa.int/tap-server/tap"
SIMBAD = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
S = requests.Session(); S.headers["User-Agent"] = "searchchev-probe"


def tap(q, maxwait=300):
    r = S.post(TAP + "/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN"},
               timeout=120, allow_redirects=False)
    loc = r.headers.get("Location")
    if not loc: return f"HTTP {r.status_code}: {r.text[:300]}"
    t0, ph = time.time(), ""
    while time.time() - t0 < maxwait:
        ph = S.get(loc + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        time.sleep(5)
    if ph != "COMPLETED": return f"phase {ph}: " + S.get(loc + "/error", timeout=60).text[:400]
    return S.get(loc + "/results/result", timeout=300).text


def run(name, fn):
    print(f"\n===== {name} =====", flush=True)
    try: fn()
    except Exception: traceback.print_exc(limit=3, file=sys.stdout)


def cols():
    print(tap("SELECT table_name, column_name, datatype FROM tap_schema.columns WHERE table_name IN "
              "('gaiadr4.gaia_source', 'gaiadr4.dr3_neighbourhood', 'gaiadr4.all_source_photometry', 'gaiadr4.ap_emission')"))


def simbad():
    q = ("SELECT COUNT(*) AS n FROM basic AS b JOIN ident AS i ON i.oidref = b.oid "
         "WHERE b.otype = 'Be*' AND i.id LIKE 'Gaia DR3 %'")
    r = S.post(SIMBAD, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=300)
    print("count Be* with Gaia DR3 id:", r.status_code, r.text[:300])
    q2 = ("SELECT TOP 5 b.main_id, b.otype, i.id, b.ra, b.dec FROM basic AS b JOIN ident AS i ON i.oidref = b.oid "
          "WHERE b.otype = 'Be*' AND i.id LIKE 'Gaia DR3 %'")
    r = S.post(SIMBAD, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q2}, timeout=300)
    print(r.status_code, r.text[:1200])
    rows = list(csv.reader(io.StringIO(r.text)))[1:] if r.status_code == 200 else []
    ids = [x[2].split()[-1] for x in rows if len(x) >= 3 and x[2].split() and x[2].split()[-1].isdigit()]
    if ids:
        print("same ids in DR4 gaia_source:", tap(f"SELECT source_id, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids)})"))


run("columns", cols)
run("SIMBAD Be stars", simbad)
