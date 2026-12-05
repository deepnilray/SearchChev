"""P2 runner for GitHub Actions. Epochs come from the Gaia DR4 bulk-download repository (EpochPhotometry parquet,
one row per transit, G band); the DataLink service is not used. The bulk files carry no rejected_by_* columns, so the
frozen script keeps every epoch with a valid G magnitude (its flag filter applies only "when present").
 (registered test: AMENDMENT_29NOV.md; periodogram frozen in dr4_lc_periods.py, unchanged).

  python p2_github.py probe    -> exit 0 and print OK if the DR4 EPOCH_PHOTOMETRY service returns rows, else print DOWN
  python p2_github.py run      -> fetch G epochs for all 550 pairs, run the frozen periodogram, score the McNemar test,
                                  write p2_epochs.csv.gz, p2_periods_*.csv, p2_result.csv
DR4 ids come from the registered match (dr4_flags_raw.csv; 1-arcsec fallback in control_pos1arcsec.csv)."""
import io, sys, time, subprocess, numpy as np, pandas as pd, requests
from scipy.stats import binomtest

URL = "https://gea.esac.esa.int/data-server/data"
ROLE = {"t": ["g_transit_time", "g_obs_time", "obs_time_g", "time_g", "g_time", "obs_time", "time"],
        "m": ["g_transit_mag", "g_mag", "mag_g", "mag"],
        "snr": ["g_transit_flux_over_error", "g_flux_over_error", "flux_over_error_g", "flux_over_error"],
        "rp": ["rejected_by_photometry"], "rv": ["rejected_by_variability", "variability_flag_g_reject"],
        "band": ["band", "passband"], "sid": ["source_id"]}


def pick(df, role):
    for c in ROLE[role]:
        if c in df.columns: return c
    return None


BULK = "https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/Photometry/EpochPhotometry/"
FILES = [l.split("\t")[0].lstrip("./") for l in open("dr4_epoch_files.txt") if l.strip()]   # bulk file list, source_id order
_foot = {}


def footer(i):
    """(row-group min, max source_id) list of bulk file i, read from the parquet footer only."""
    if i not in _foot:
        import fsspec, pyarrow.parquet as pq
        for k in range(6):
            try:
                with fsspec.filesystem("https").open(BULK + FILES[i], block_size=2 ** 20) as f:
                    m = pq.ParquetFile(f).metadata
                j = m.schema.names.index("source_id")
                _foot[i] = [(m.row_group(r).column(j).statistics.min, m.row_group(r).column(j).statistics.max)
                            for r in range(m.num_row_groups)]; break
            except Exception as e:
                print("footer retry", i, e, flush=True); time.sleep(10 * (k + 1))
    return _foot[i]


def locate(sid):
    lo, hi = 0, len(FILES) - 1
    while lo < hi:                      # first file whose max source_id >= sid
        mid = (lo + hi) // 2
        if footer(mid)[-1][1] < sid: lo = mid + 1
        else: hi = mid
    hits = [(i, r) for i in (lo, lo + 1) if i < len(FILES) for r, (a, b) in enumerate(footer(i)) if a <= sid <= b]
    return hits or None   # a star's transits can straddle row groups or files: return all of them


def fetch_bulk(dr4_ids):
    """G-band epochs of the given DR4 sources from the bulk-download repository (one row per transit)."""
    import fsspec, pyarrow.parquet as pq
    loc = {}
    for s in dr4_ids:
        for x in (locate(int(s)) or []):
            loc.setdefault(x, []).append(int(s))
    def one(item):
        (i, r), ss = item
        for k in range(6):
            try:
                with fsspec.filesystem("https").open(BULK + FILES[i], block_size=8 * 2 ** 20) as f:
                    t = pq.ParquetFile(f).read_row_group(r, columns=["source_id", "g_obs_time", "g_mag", "g_flux_over_error"]).to_pandas()
                return t[t.source_id.isin(ss)]
            except Exception as e:
                print("read retry", FILES[i], e, flush=True); time.sleep(20 * (k + 1))
        raise RuntimeError("could not read " + FILES[i])
    from concurrent.futures import ThreadPoolExecutor
    out = []
    with ThreadPoolExecutor(8) as ex:
        for n, t in enumerate(ex.map(one, sorted(loc.items()))):
            out.append(t); print("row groups read", n + 1, "of", len(loc), flush=True)
    return pd.concat(out) if out else pd.DataFrame(columns=["source_id", "g_obs_time", "g_mag", "g_flux_over_error"])


def fetch(dr4_ids):
    q = dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", ID=",".join(f"Gaia DR4 {i}" for i in dr4_ids),
             LINKING_PARAMETER="SOURCE_ID", RELEASE="Gaia DR4", FORMAT="csv", VALID_DATA="false", DATA_STRUCTURE="RAW")
    r = requests.get(URL, params=q, timeout=300)
    if r.status_code != 200 or not r.text.strip() or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"HTTP {r.status_code}: {r.text[:200]}")
    return pd.read_csv(io.StringIO(r.text), comment="#")


def ids():
    f = pd.read_csv("dr4_flags_raw.csv").sort_values(["sid", "probable_match", "angular_distance"],
                                                     ascending=[True, False, True]).drop_duplicates("sid")
    p = pd.read_csv("control_pos1arcsec.csv")
    return dict(zip(pd.concat([f.sid, p.sid]), pd.concat([f.dr4_id, p.dr4_id])))


def to_long(df, map34):
    sc, tc, mc, nc = pick(df, "sid"), pick(df, "t"), pick(df, "m"), pick(df, "snr")
    df = df[df[nc].astype(float) > 0]
    bc = pick(df, "band")
    if bc: df = df[df[bc].astype(str).str.upper() == "G"]
    out = pd.DataFrame({"dr3_source_id": df[sc].map(map34), "time": df[tc].astype(float), "mag": df[mc].astype(float),
                        "mag_err": 1.0857 / df[nc].astype(float)})
    for role, name in (("rp", "rejected_by_photometry"), ("rv", "rejected_by_variability")):
        c = pick(df, role)
        if c: out[name] = df[c].astype(str).str.lower().isin(["true", "1", "t"])
    return out.dropna(subset=["time", "mag", "mag_err"])


def main():
    M = ids(); C = pd.read_csv("control_list.csv")
    if sys.argv[1] == "probe":
        try:
            d = fetch_bulk([M[int(C.control_source_id.iloc[0])]]); ok = len(d) > 0
        except Exception as e:
            print("DOWN", e); return
        print("OK" if ok else "DOWN empty/unknown columns:" + ",".join(d.columns)); return
    stars = pd.unique(pd.concat([C.paired_candidate, C.control_source_id]).astype("int64"))
    m43 = {M[s]: s for s in stars if s in M}
    parts = [to_long(fetch_bulk(list(m43)), m43)]
    E = pd.concat(parts); E.to_csv("p2_epochs.csv.gz", index=False)
    E.to_csv("p2_epochs.csv", index=False)
    C[["paired_candidate", "paired_ztf_period_d"]].drop_duplicates("paired_candidate").rename(
        columns={"paired_candidate": "dr3_source_id", "paired_ztf_period_d": "ztf_period_d"}).to_csv("p2_per_cand.csv", index=False)
    C[["control_source_id", "paired_ztf_period_d"]].rename(
        columns={"control_source_id": "dr3_source_id", "paired_ztf_period_d": "ztf_period_d"}).to_csv("p2_per_ctrl.csv", index=False)
    for w in ("cand", "ctrl"):
        subprocess.run([sys.executable, "dr4_lc_periods.py", "p2_epochs.csv", f"p2_per_{w}.csv", f"p2_periods_{w}.csv"], check=True)
    a = pd.read_csv("p2_periods_cand.csv").set_index("dr3_source_id"); b = pd.read_csv("p2_periods_ctrl.csv").set_index("dr3_source_id")
    C = C[C.paired_candidate.isin(a.index) & C.control_source_id.isin(b.index)]
    pc = a.loc[C.paired_candidate].fap_at_ztf_period.values < 1e-3; qc = b.loc[C.control_source_id].fap_at_ztf_period.values < 1e-3
    bb, cc = int((pc & ~qc).sum()), int((~pc & qc).sum())
    p = binomtest(cc, bb + cc, 0.5, alternative="less").pvalue if bb + cc else 1.0
    res = dict(pairs_scored=len(C), cand_detected=int(pc.sum()), ctrl_detected=int(qc.sum()), b=bb, c=cc, p=p,
               verdict="PASS" if p < 1e-3 and bb > cc else "FAIL")
    pd.Series(res).to_csv("p2_result.csv", header=["value"]); print(res)


if __name__ == "__main__":
    main()
