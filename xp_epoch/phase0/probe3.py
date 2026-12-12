"""Phase 0 probe 3 (read-only). Probe 2 showed: the bulk bucket holds epoch XP spectra only as a 'golden sample'
(Gaia/gdr4/Golden_sample/XpEpochSpectrumGoldenSample/), and the ESA DataLink links endpoint answered HTTP 500.
This probe: (1) sizes the golden sample from its _data_file_sizes.txt and reads one file (schema, array lengths,
rows and bytes per source) for spectra and crowding; (2) retries ESA DataLink with other ID forms and the direct data endpoint.
  python -u probe3.py > probe3_report.txt"""
import re, time, sys, io, zipfile, traceback
import requests

HOST = "https://gaia-dr4.eu-1.cdn77-storage.com/"
GS = "Gaia/gdr4/Golden_sample/"
S = requests.Session(); S.headers["User-Agent"] = "searchchev-probe"
SIDS = [2208029840633355008, 2148775063063610496]   # two G~11 sources from probe 2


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


@step("Golden-sample products: file counts, total size, one file")
def golden():
    import fsspec, aiohttp, pyarrow.parquet as pq
    fs = fsspec.filesystem("https", client_kwargs={"timeout": aiohttp.ClientTimeout(total=1800)})
    for prod in ["XpEpochSpectrumGoldenSample", "XpEpochCrowdingGoldenSample", "EpochPhotometryCcdGoldenSample"]:
        r = S.get(HOST + GS + prod + "/_data_file_sizes.txt", timeout=120)
        lines = [l.split() for l in r.text.splitlines() if l.strip()]
        sizes = [int(x[-1]) for x in lines if x[-1].isdigit()]
        print(f"\n{prod}: HTTP {r.status_code}, files {len(sizes)}, total {sum(sizes) / 1e9:.2f} GB, head {lines[:2]}")
        if not sizes: continue
        try:
            one_file(fs, pq, prod, next(x[0] for x in lines if x[-1].isdigit()).lstrip("./"), sizes)
        except Exception:
            traceback.print_exc(limit=3, file=sys.stdout)


def one_file(fs, pq, prod, key, sizes):
        with fs.open(HOST + GS + prod + "/" + key, block_size=2 ** 20) as fh:
            pf = pq.ParquetFile(fh); m = pf.metadata
            print(pf.schema_arrow)
            print("file", key, "rows", m.num_rows, "row groups", m.num_row_groups, "bytes", fh.size)
            t = pf.read_row_group(0).to_pandas()
        if not len(t): return
        for c in t.columns:
            v = t[c].iloc[0]
            if hasattr(v, "__len__") and not isinstance(v, str):
                L = t[c].map(lambda a: len(a) if a is not None else -1)
                print(f"  {c}: array, length min {L.min()} median {L.median()} max {L.max()}, first values {list(v)[:5]}")
            else:
                print(f"  {c} = {v}")
        if "source_id" in t:
            ns = t.source_id.nunique(); per = t.groupby("source_id").size()
            bps = fh.size / m.num_rows * len(t) / ns
            print(f"  sources in rg0 {ns}, rows/source median {per.median()} max {per.max()}, bytes/source {bps:.0f}")
            print(f"  estimated sources in whole product: {sum(sizes) / bps:,.0f}")
            for c in [c for c in t.columns if re.search(r"(?i)band|xp_type|instrument", c)]:
                if hasattr(t[c].iloc[0], "__len__") and not isinstance(t[c].iloc[0], str): continue
                print("  value counts", c, t[c].value_counts().to_dict())


@step("ESA DataLink retries")
def datalink():
    links = "https://gea.esac.esa.int/data-server/datalink/links"
    data = "https://gea.esac.esa.int/data-server/data"
    sid = SIDS[0]
    for p in [{"ID": f"Gaia DR4 {sid}"}, {"ID": str(sid)}, {"ID": f"Gaia DR4 {sid}", "RELEASE": "Gaia DR4"}]:
        r = S.get(links, params=p, timeout=120)
        print("links", p, "->", r.status_code); print(r.text[:1500])
        if r.status_code == 200: break
    for rt in ["XP_EPOCH_SPECTRUM", "XP_EPOCH", "EPOCH_XP", "XP_EPOCH_SPECTRUM_CROWDING"]:
        p = {"RETRIEVAL_TYPE": rt, "ID": ",".join(str(s) for s in SIDS), "FORMAT": "votable", "RELEASE": "Gaia DR4",
             "DATA_STRUCTURE": "INDIVIDUAL", "VALID_DATA": "false"}
        t0 = time.time(); r = S.get(data, params=p, timeout=300)
        print(f"\ndata {rt} -> HTTP {r.status_code}, {len(r.content)} bytes, {time.time() - t0:.1f} s, type {r.headers.get('content-type')}")
        if r.status_code != 200: print(r.text[:600]); continue
        if r.content[:2] == b"PK":
            z = zipfile.ZipFile(io.BytesIO(r.content)); names = z.namelist(); print("zip entries", names[:6])
            body = z.read(names[0]) if names else b""
        else:
            body = r.content
        print(body[:1200])
        try:
            from astropy.io.votable import parse
            for tb in parse(io.BytesIO(body)).iter_tables():
                a = tb.to_table(); print("table rows", len(a), "cols", a.colnames)
                for c in a.colnames:
                    v = a[c][0]; print(f"   {c}: shape {getattr(v, 'shape', '')} {str(v)[:60]}")
        except Exception as e:
            print("unparsable:", repr(e)[:200])
        break


if __name__ == "__main__":
    golden()
    datalink()
