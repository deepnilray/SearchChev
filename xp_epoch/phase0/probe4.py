"""Phase 0 probe 4 (read-only): which sources does the bulk 'golden sample' of epoch XP spectra cover?
For 4 golden-sample files spread over the sky, read only the source_id column, then ask ESA TAP for the
G<15 sources of gaia_source inside each file's source_id range and report the fraction present in the file.
  python -u probe4.py > probe4_report.txt"""
import re, time, sys, traceback
import requests

HOST = "https://gaia-dr4.eu-1.cdn77-storage.com/"
PROD = "Gaia/gdr4/Golden_sample/XpEpochSpectrumGoldenSample/"
TAP = "https://gea.esac.esa.int/tap-server/tap"
S = requests.Session(); S.headers["User-Agent"] = "searchchev-probe"


def tap(q, maxwait=300):
    r = S.post(TAP + "/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN"},
               timeout=120, allow_redirects=False)
    loc = r.headers.get("Location")
    if not loc: raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
    t0, ph = time.time(), ""
    while time.time() - t0 < maxwait:
        ph = S.get(loc + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        time.sleep(5)
    if ph != "COMPLETED": raise RuntimeError(f"phase {ph}: " + S.get(loc + "/error", timeout=60).text[:300])
    return S.get(loc + "/results/result", timeout=300).text


def main():
    import fsspec, aiohttp, pyarrow.parquet as pq
    fs = fsspec.filesystem("https", client_kwargs={"timeout": aiohttp.ClientTimeout(total=1800)})
    lines = [l.split() for l in S.get(HOST + PROD + "_data_file_sizes.txt", timeout=120).text.splitlines() if l.strip()]
    keys = [x[0].lstrip("./") for x in lines if x[-1].isdigit()]
    def ids_of(k):
        with fs.open(HOST + PROD + k, block_size=2 ** 20) as fh:
            return set(pq.ParquetFile(fh).read(columns=["source_id"]).column("source_id").to_pylist())
    picks = [int(f * (len(keys) - 1)) for f in (0.1, 0.35, 0.6, 0.85)]
    tot_in = tot_all = 0
    for i in picks:
        key = keys[i]
        try:
            ids = ids_of(key)
            lo, hi = min(ids), max(ids)
            near = set()   # neighbouring files, in case source_id ranges of adjacent files overlap
            for j in (i - 1, i + 1):
                if 0 <= j < len(keys):
                    nb = ids_of(keys[j]); print(f"  neighbour {keys[j]}: ids {min(nb)}..{max(nb)}"); near |= nb
            print(f"  file {key}: ids {lo}..{hi}")
            ids |= {x for x in near if lo <= x <= hi}
            n_all = tap(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo} AND {hi}").split()[-1]
            bright = tap(f"SELECT source_id, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo} AND {hi} "
                         f"AND phot_g_mean_mag < 15").splitlines()[1:]
            b = [int(l.split(",")[0]) for l in bright if l.strip()]
            inside = sum(1 for s in b if s in ids)
            tot_in += inside; tot_all += len(b)
            print(f"{key}: golden sources {len(ids)}, gaia_source in range {n_all}, "
                  f"G<15 in range {len(b)}, of which in golden file {inside}", flush=True)
        except Exception:
            traceback.print_exc(limit=3, file=sys.stdout)
    print(f"\nTOTAL G<15 coverage: {tot_in}/{tot_all}")


if __name__ == "__main__":
    main()
