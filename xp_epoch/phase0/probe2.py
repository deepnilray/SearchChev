"""Phase 0 probe 2 (read-only). Probe 1 showed: the bulk host has no HTML listings (S3 bucket, GET on a folder is 404),
xp_epoch_spectrum and epoch_photometry_ccd are not TAP tables (DataLink products), and ESA ADQL rejects CASE.
This probe: (1) lists the S3 bucket by prefix to find the XP epoch product and reads one Parquet footer,
(2) gets G<15 counts and the all_source_flags columns from ESA TAP, (3) tests ESA DataLink for XP epoch spectra.
  python -u probe2.py > probe2_report.txt"""
import re, time, sys, io, traceback
import xml.etree.ElementTree as ET
import requests

HOST = "https://gaia-dr4.eu-1.cdn77-storage.com/"
ESA_TAP = "https://gea.esac.esa.int/tap-server/tap"
ESA_DL = "https://gea.esac.esa.int/data-server/datalink/links"
S = requests.Session(); S.headers["User-Agent"] = "searchchev-probe"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"


def step(name):
    def deco(fn):
        def run(*a, **k):
            print(f"\n===== {name} =====", flush=True); t0 = time.time()
            try:
                return fn(*a, **k)
            except Exception:
                traceback.print_exc(limit=3, file=sys.stdout)
            finally:
                print(f"[{name}: {time.time() - t0:.1f} s]", flush=True)
        return run
    return deco


def s3_list(prefix, delimiter="/", max_pages=3):
    """S3 ListObjects (v1, marker paging). Returns (sub-prefixes, [(key, size)])."""
    pres, objs, marker = [], [], ""
    for _ in range(max_pages):
        r = S.get(HOST, params={"prefix": prefix, "delimiter": delimiter, "marker": marker}, timeout=120)
        if r.status_code != 200:
            print("  list", prefix, "HTTP", r.status_code, r.text[:300]); break
        root = ET.fromstring(r.content)
        tag = lambda e, t: e.find(NS + t) if e.find(NS + t) is not None else e.find(t)
        for cp in list(root.iter(NS + "CommonPrefixes")) + list(root.iter("CommonPrefixes")):
            pres.append(tag(cp, "Prefix").text)
        for c in list(root.iter(NS + "Contents")) + list(root.iter("Contents")):
            objs.append((tag(c, "Key").text, int(tag(c, "Size").text)))
        trunc = tag(root, "IsTruncated")
        if trunc is None or trunc.text != "true": break
        nm = tag(root, "NextMarker")
        marker = nm.text if nm is not None else max(([objs[-1][0]] if objs else []) + ([pres[-1]] if pres else []) + [""])
        if not marker: break
    return pres, objs


@step("Bucket tree under Gaia/gdr4/ (3 levels, product folders only)")
def tree():
    found = []
    pres, objs = s3_list("Gaia/gdr4/")
    print("top:", pres, [o for o in objs][:10])
    for p in pres:
        sub, so = s3_list(p)
        print(p, "->", [s[len(p):] for s in sub][:40], [(k[len(p):], n) for k, n in so][:10])
        for q in sub:
            if re.search(r"(?i)xp|spectr|crowd|ccd", q): found.append(q)
    return found


@step("XP epoch product folder: index files and first Parquet footer")
def product(folders):
    import fsspec, pyarrow.parquet as pq
    for f in folders:
        sub, objs = s3_list(f)
        print(f, "| subfolders", len(sub), sub[:5], "| files", [(k[len(f):], n) for k, n in objs][:10])
    xp = [f for f in folders if re.search(r"(?i)xp.*epoch|epoch.*(xp|spectr)", f)] or [f for f in folders if re.search(r"(?i)xp", f)]
    if not xp: print("no XP folder found"); return
    f = xp[0]
    # descend data/region=.../sector_.../ to the first parquet; count regions to estimate file count
    path, total_files_est = f, None
    for _ in range(5):
        sub, objs = s3_list(path, max_pages=1)
        pq_ = [o for o in objs if o[0].endswith(".parquet")]
        if pq_: key, size = pq_[0]; print("first file", key, size, "| parquet files in folder", len(pq_)); break
        if not sub: print("dead end at", path, objs[:5]); return
        print(" ", path, "->", len(sub), "subfolders, e.g.", [s[len(path):] for s in sub[:3]])
        path = sub[0]
    else:
        return
    with fsspec.filesystem("https").open(HOST + key, block_size=2 ** 20) as fh:
        pf = pq.ParquetFile(fh); m = pf.metadata
        print("schema:\n", pf.schema_arrow)
        print("rows", m.num_rows, "row groups", m.num_row_groups, "file bytes", fh.size)
        g = m.row_group(0)
        for c in range(g.num_columns):
            print(f"  {g.column(c).path_in_schema:45s} compressed {g.column(c).total_compressed_size:>12d}")
        t = pf.read_row_group(0).to_pandas()
    print("rg0 rows", len(t), "rg0 compressed bytes", sum(g.column(c).total_compressed_size for c in range(g.num_columns)))
    if len(t):
        for c in t.columns:
            v = t[c].iloc[0]
            print(f"  {c}: {type(v).__name__}" + (f" len {len(v)}" if hasattr(v, '__len__') and not isinstance(v, str) else f" = {v}"))
        if "source_id" in t:
            ns = t.source_id.nunique()
            print("sources in rg0", ns, "| rows per source median", t.groupby("source_id").size().median(),
                  "| compressed bytes per source", round(fh.size / m.num_rows * len(t) / ns))


def tap(q, maxwait=900):
    r = S.post(ESA_TAP + "/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN"},
               timeout=120, allow_redirects=False)
    loc = r.headers.get("Location")
    if not loc: return f"HTTP {r.status_code}: {r.text[:500]}"
    t0, ph = time.time(), ""
    while time.time() - t0 < maxwait:
        ph = S.get(loc + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        time.sleep(10)
    if ph == "ERROR": return "ERROR: " + S.get(loc + "/error", timeout=60).text[:800]
    if ph != "COMPLETED": return f"phase {ph}"
    return S.get(loc + "/results/result", timeout=300).text


@step("ESA TAP: columns of all_source_flags and photometry columns of gaia_source")
def cols():
    print(tap("SELECT table_name, column_name, datatype FROM tap_schema.columns WHERE table_name = 'gaiadr4.all_source_flags' "
              "OR (table_name = 'gaiadr4.gaia_source' AND (column_name LIKE '%phot_g%' OR column_name LIKE 'has%' OR column_name LIKE '%xp%'))", 300)[:8000])


@step("ESA TAP: one bright source id")
def one_source():
    out = tap("SELECT TOP 3 source_id, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE phot_g_mean_mag BETWEEN 11 AND 11.01", 300)
    print(out[:500])
    ids = re.findall(r"^(\d{6,})", out, re.M)
    return int(ids[0]) if ids else None


@step("ESA DataLink: products for one source and XP epoch download")
def datalink(sid):
    if not sid: print("no source id"); return
    r = S.get(ESA_DL, params={"ID": f"Gaia DR4 {sid}"}, timeout=120)
    print("links HTTP", r.status_code, len(r.text)); print(r.text[:5000])
    urls = [u.replace("&amp;", "&") for u in re.findall(r"<TD>(https?://[^<]+)</TD>", r.text)]
    print("all access URLs:"); [print("  ", u) for u in urls]
    xp = [u for u in urls if re.search(r"(?i)xp.*epoch|epoch.*xp", u)]
    for u in xp[:2]:
        t0 = time.time(); d = S.get(u, timeout=300)
        print("download", u, "->", d.status_code, len(d.content), "bytes in", round(time.time() - t0, 1), "s")
        print("content-type", d.headers.get("content-type")); print(d.content[:2500])
        try:
            from astropy.io.votable import parse
            vt = parse(io.BytesIO(d.content))
            for tb in vt.iter_tables():
                a = tb.to_table(); print("table", tb.name, "rows", len(a), "cols", a.colnames)
                for c in a.colnames:
                    v = a[c][0]; print(f"   {c}: shape {getattr(v, 'shape', '')} first {str(v)[:80]}")
        except Exception as e:
            print("not a VOTable or unparsable:", repr(e)[:300])


@step("ESA TAP: counts G<13, G<14, G<15")
def counts():
    for m in (13, 14, 15):
        print(f"G<{m}:", tap(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE phot_g_mean_mag < {m}", 300)[:300].replace("\n", " "))


if __name__ == "__main__":
    folders = tree() or []
    product(folders)
    cols()
    datalink(one_source())
    counts()
