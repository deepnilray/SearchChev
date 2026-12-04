"""P2 runner for GitHub Actions (registered test: AMENDMENT_29NOV.md; periodogram frozen in dr4_lc_periods.py, unchanged).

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
            d = fetch([M[int(C.control_source_id.iloc[0])]]); ok = len(d) > 0 and pick(d, "t") is not None
        except Exception as e:
            print("DOWN", e); return
        print("OK" if ok else "DOWN empty/unknown columns:" + ",".join(d.columns)); return
    stars = pd.unique(pd.concat([C.paired_candidate, C.control_source_id]).astype("int64"))
    m43 = {M[s]: s for s in stars if s in M}
    parts, todo = [], list(m43)
    for i in range(0, len(todo), 20):
        for k in range(6):
            try: parts.append(to_long(fetch(todo[i:i + 20]), m43)); break
            except Exception as e: print("retry", i, e, flush=True); time.sleep(30 * (k + 1))
        print("fetched", i + 20, "of", len(todo), flush=True)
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
