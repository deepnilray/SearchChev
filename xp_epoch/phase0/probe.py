"""Phase 0 probe (read-only): where and how Gaia DR4 epoch BP/RP spectra can be read, their format and volume.
Prints a report; writes nothing but probe_report.txt. Every step is independent and failures are printed, not raised.
  python probe.py > probe_report.txt"""
import re, time, json, io, sys, traceback
from urllib.parse import urljoin
import requests

CDN = "https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/"
ESA_TAP = "https://gea.esac.esa.int/tap-server/tap"
ESA_DL = "https://gea.esac.esa.int/data-server/datalink/links"
ARI_TAP = "https://gaia.ari.uni-heidelberg.de/tap"
S = requests.Session(); S.headers["User-Agent"] = "searchchev-probe"


def step(name):
    def deco(fn):
        def run(*a, **k):
            print(f"\n===== {name} =====", flush=True)
            t0 = time.time()
            try:
                return fn(*a, **k)
            except Exception:
                traceback.print_exc(limit=3, file=sys.stdout)
            finally:
                print(f"[{name}: {time.time() - t0:.1f} s]", flush=True)
        return run
    return deco


def get(url, **kw):
    r = S.get(url, timeout=kw.pop("timeout", 60), **kw)
    return r


def links_of(base, text):
    """Folder-relative links in an HTML listing, whether hrefs are relative, absolute-path or full URLs."""
    out = set()
    for l in re.findall(r'href="([^"?#]+)"', text):
        u = urljoin(base, l)
        if u.startswith(base) and len(u) > len(base): out.add(u[len(base):])
    if not out: print("   no links parsed; raw listing head:\n", text[:2000])
    return sorted(out)


@step("CDN listings")
def cdn_listing():
    """Print every link under the DR4 root and one level below, so the XP epoch product folder can be found."""
    found = {}
    todo = [""]
    seen = set()
    for depth in range(3):
        nxt = []
        for p in todo:
            if p in seen: continue
            seen.add(p)
            r = get(CDN + p)
            links = links_of(CDN + p, r.text)
            print(f"{CDN + p} -> HTTP {r.status_code}, {len(r.text)} bytes, {len(links)} links")
            for l in links[:60]: print("   ", l)
            if len(links) > 60: print(f"    ... {len(links) - 60} more")
            for l in links:
                if l.endswith("/") and depth < 2 and (depth == 0 or re.search(r"(?i)xp|spectr|crowd", p + l)):
                    nxt.append(p + l)
                if re.search(r"(?i)xp.*epoch|epoch.*xp|crowd", p + l): found[p + l] = 1
        todo = nxt
    print("XP-epoch-like paths:", list(found)[:40])
    return list(found)


@step("CDN index files")
def cdn_index(dirs):
    """Look for checksum/size index files in XP epoch folders (EpochPhotometry used a tab-separated path/size list)."""
    out = {}
    for d in dirs:
        if not d.endswith("/"): continue
        for name in ["_MD5SUM.txt", "MD5SUM.txt", "_SHA256SUM.txt", "files.txt", "index.txt", "_index.txt"]:
            r = get(CDN + d + name, timeout=120)
            print(d + name, r.status_code, len(r.content))
            if r.status_code == 200 and len(r.content) > 100:
                lines = r.text.splitlines()
                print("   lines:", len(lines)); print("   head:", lines[:3])
                out[d] = lines
                break
    return out


def first_parquet(path):
    """depth-first walk of CDN folder listings until the first .parquet file."""
    for _ in range(8):
        r = get(CDN + path)
        links = links_of(CDN + path, r.text)
        pq_ = [l for l in links if l.endswith(".parquet")]
        if pq_: return path + pq_[0], len(pq_)
        dirs = [l for l in links if l.endswith("/")]
        if not dirs: return None, 0
        path = path + dirs[0]
    return None, 0


@step("Parquet schema and sizes")
def parquet_probe(folder):
    import fsspec, pyarrow.parquet as pq
    fn, n_in_dir = first_parquet(folder)
    print("first file:", fn, "| parquet files in its folder:", n_in_dir)
    if not fn: return
    with fsspec.filesystem("https").open(CDN + fn, block_size=2 ** 20) as f:
        pf = pq.ParquetFile(f)
        m = pf.metadata
        print("schema:\n", pf.schema_arrow)
        print("rows", m.num_rows, "row groups", m.num_row_groups, "file bytes", f.size)
        j = m.schema.names.index("source_id") if "source_id" in m.schema.names else None
        for r in range(min(3, m.num_row_groups)):
            g = m.row_group(r)
            st = g.column(j).statistics if j is not None else None
            print(f" rg{r}: rows {g.num_rows}, uncompressed {g.total_byte_size}, sid {st.min if st else '?'}..{st.max if st else '?'}")
            for c in range(g.num_columns):
                cc = g.column(c)
                print(f"    {cc.path_in_schema:40s} compressed {cc.total_compressed_size:>12d}")
        t = pf.read_row_group(0).to_pandas()
    print(t.head(3).T.to_string()[:4000])
    if len(t) and "source_id" in t:
        n_src = t.source_id.nunique()
        print("rows per source in rg0: median", t.groupby("source_id").size().median(), "| sources", n_src)
        print("compressed bytes per source (file):", round(f.size / max(1, m.num_rows) * len(t) / n_src))
    for c in t.columns:
        if not len(t): break
        v = t[c].iloc[0]
        if hasattr(v, "__len__") and not isinstance(v, str): print(f"array column {c}: length {len(v)}")
    return int(t.source_id.iloc[0]) if len(t) and "source_id" in t else None


def tap(base, q, maxwait=900):
    r = S.post(base + "/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN"},
               timeout=120, allow_redirects=False)
    loc = r.headers.get("Location")
    if not loc: return f"HTTP {r.status_code}: {r.text[:500]}"
    t0 = time.time()
    while time.time() - t0 < maxwait:
        ph = get(loc + "/phase").text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        time.sleep(10)
    if ph != "COMPLETED": return f"phase {ph}: " + get(loc + "/error").text[:800] if ph == "ERROR" else f"phase {ph}"
    return get(loc + "/results/result", timeout=300).text


@step("ESA TAP: DR4 tables")
def esa_tables():
    print(tap(ESA_TAP, "SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'", maxwait=300)[:20000])


@step("ESA TAP: columns of xp_epoch / short-timescale / ccd tables")
def esa_cols():
    q = ("SELECT table_name, column_name, datatype, unit FROM tap_schema.columns WHERE table_name LIKE 'gaiadr4.%' AND "
         "(table_name LIKE '%xp_epoch%' OR table_name LIKE '%short_timescale%' OR table_name LIKE '%ccd%' OR table_name LIKE '%crowd%')")
    print(tap(ESA_TAP, q, maxwait=300)[:20000])


@step("ESA TAP: sources with G < 15 (and < 13, < 14)")
def esa_counts():
    q = ("SELECT SUM(CASE WHEN phot_g_mean_mag < 13 THEN 1 ELSE 0 END) AS n13, SUM(CASE WHEN phot_g_mean_mag < 14 THEN 1 ELSE 0 END) AS n14, "
         "COUNT(*) AS n15 FROM gaiadr4.gaia_source WHERE phot_g_mean_mag < 15")
    print(tap(ESA_TAP, q, maxwait=1500)[:2000])


@step("ESA DataLink: products for one source and XP epoch download test")
def esa_datalink(sid):
    if not sid: print("no source id"); return
    for idfmt in [f"Gaia DR4 {sid}", str(sid)]:
        r = get(ESA_DL, params={"ID": idfmt}, timeout=120)
        print(idfmt, "->", r.status_code, len(r.text)); print(r.text[:6000])
        urls = re.findall(r"<TD>(https?://[^<]+)</TD>", r.text)
        xp = [u for u in urls if re.search(r"(?i)xp.*epoch|epoch.*xp", u)]
        print("XP epoch access URLs:", xp[:5])
        for u in xp[:1]:
            t0 = time.time(); d = get(u.replace("&amp;", "&"), timeout=300)
            print("download", d.status_code, len(d.content), "bytes in", round(time.time() - t0, 1), "s")
            print(d.content[:1500])
        if r.status_code == 200: break


@step("ARI TAP: DR4 XP tables")
def ari():
    q = "SELECT table_name FROM tap_schema.tables WHERE table_name LIKE '%dr4%' AND (table_name LIKE '%xp%' OR table_name LIKE '%short%' OR table_name LIKE '%ccd%')"
    for base in [ARI_TAP]:
        r = S.get(base + "/sync", params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=180)
        print(base, r.status_code); print(r.text[:5000])


if __name__ == "__main__":
    paths = cdn_listing() or []
    folders = sorted({p if p.endswith("/") else p[:p.rfind("/") + 1] for p in paths} - {""})
    cdn_index([p for p in folders if re.search(r"(?i)xp|crowd", p)])
    sid = None
    for f in folders:
        if re.search(r"(?i)xp.*epoch.*spec|epoch.*xp", f):
            sid = parquet_probe(f) or sid
            break
    esa_tables(); esa_cols(); esa_datalink(sid); ari(); esa_counts()
