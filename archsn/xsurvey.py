#!/usr/bin/env python3
"""Cross-survey check of held Gaia DR4 flares (SearchChev channel 21).

Input : sealed parquet (source_id, ra, dec, t_peak_mjd, baseline, rise, ...).
For each candidate ask: did an independent survey see the same object brighten at the same time?
  ZTF   (IRSA nph_light_curves, 1.5")  : coverage from MJD ~58190 (Mar 2018)
  NEOWISE (IRSA TAP neowiser_p1bs_psd, 3"): 6-month visits across the whole Gaia window
  PS1 DR2 detections (MAST, 1.5")     : 2009-2014, prior variability only
Verdicts:
  CONFIRMED   an independent survey shows a brightening >= DM_CONF inside the flare window
  RECURRENT   ZTF shows >= 2 separate outbursts (likely a variable star / CV, not a one-off transient)
  APPEARED    an independent survey detects the source only inside the flare window
  NOT_SEEN    ZTF has >= 2 points within 15 d of the Gaia peak and saw no brightening (W1 alone never decides)
  NO_COVERAGE no survey covered the flare window
  INCOMPLETE  a query failed after retries (rerun later; never counted as NOT_SEEN)
Outputs: xsurvey.parquet (sealed by the workflow with seal.py); public: xsurvey_counts.csv (counts only, no coordinates).

usage: python archsn/xsurvey.py IN.parquet.age OUTDIR [--shard I --nshards N] [--control]
"""
import argparse, io, os, sys, time
import numpy as np, pandas as pd, requests

DM_CONF = 0.5          # mag brightening needed for confirmation
WIN = (-40.0, 120.0)   # flare window in days around the Gaia peak
UA = {"User-Agent": "SearchChev-xsurvey/1.0 (github.com/deepnilray/SearchChev)"}

def log(*a): print(*a, file=sys.stderr, flush=True)

def get(url, params=None, tries=3, timeout=60):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout)
            if r.status_code == 200: return r.text if r.text.strip() else ""
            log("  http", r.status_code, url.split("/")[2])
        except Exception as e:
            log("  err", type(e).__name__, url.split("/")[2])
        time.sleep(4 * (k + 1))
    return None

def ztf(ra, dec):
    t = get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            {"POS": f"CIRCLE {ra} {dec} 0.000417", "BAD_CATFLAGS_MASK": "65535", "FORMAT": "csv"})
    if t is None: return None
    if not t: return pd.DataFrame(columns=["mjd", "mag", "magerr", "band"])
    d = pd.read_csv(io.StringIO(t))
    if not {"mjd", "mag", "filtercode"} <= set(d.columns): return None
    if not len(d): return d.iloc[0:0]
    return d[["mjd", "mag", "magerr", "filtercode"]].rename(columns={"filtercode": "band"})

def neowise(ra, dec):
    q = ("SELECT mjd,w1mpro,w1sigmpro FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra},{dec},0.000833))=1 AND qual_frame>0")
    t = get("https://irsa.ipac.caltech.edu/TAP/sync", {"QUERY": q, "FORMAT": "csv"}, timeout=90)
    if t is None: return None
    if not t: return pd.DataFrame(columns=["mjd", "mag", "magerr", "band"])
    d = pd.read_csv(io.StringIO(t))
    if not {"mjd", "w1mpro", "w1sigmpro"} <= set(d.columns): return None
    d = d.dropna(subset=["w1mpro", "w1sigmpro"])   # null sigma = upper limit
    if not len(d): return d
    d = d.sort_values("mjd"); d["visit"] = np.cumsum(np.r_[0, np.diff(d.mjd.values) > 30])
    v = d.groupby("visit").agg(mjd=("mjd", "median"), mag=("w1mpro", "median"), n=("w1mpro", "size")).reset_index()
    v["magerr"] = d.groupby("visit").w1mpro.std().values / np.sqrt(v.n.clip(lower=1)); v["band"] = "W1"
    return v[["mjd", "mag", "magerr", "band"]]

def ps1(ra, dec):
    t = get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
            {"ra": ra, "dec": dec, "radius": 0.000417, "columns": "[obsTime,psfFlux,filterID]"})
    if t is None: return None
    if not t: return pd.DataFrame(columns=["mjd", "mag", "magerr", "band"])
    d = pd.read_csv(io.StringIO(t))
    if not {"obsTime", "psfFlux", "filterID"} <= set(d.columns): return None
    d = d[d.psfFlux > 0]
    if not len(d): return d
    return pd.DataFrame({"mjd": d.obsTime, "mag": -2.5 * np.log10(d.psfFlux) + 8.9, "magerr": np.nan,
                         "band": "ps1_" + d.filterID.astype(str)})

def flare_test(d, tpk, near_days=15.0):
    """Per band: baseline = median outside the window; brightening = baseline - mags inside the window.
    Returns (covered_near_peak, best_dm, n_in, appeared). A brightening needs >= 2 points above
    max(DM_CONF, 3 sigma of the band's own scatter). covered_near_peak needs >= 2 points within
    +-near_days of the Gaia peak plus >= 3 baseline points. appeared: >= 2 detections in the window
    and fewer than 3 outside it (source only visible during the flare)."""
    if d is None or not len(d) or not np.isfinite(tpk): return False, np.nan, 0, False
    best, cov, nin, app = 0.0, False, 0, False
    for b, g in d.groupby("band"):
        dt = g.mjd.values - tpk
        inside = (dt >= WIN[0]) & (dt <= WIN[1]); out = ~inside
        if inside.sum() >= 2 and out.sum() < 3: app = True
        if out.sum() < 3 or inside.sum() < 1: continue
        if (np.abs(dt) <= near_days).sum() >= 2: cov = True
        nin += int(inside.sum())
        base = np.median(g.mag.values[out]); sig = 1.4826 * np.median(np.abs(g.mag.values[out] - base)) + 0.02
        bri = base - g.mag.values[inside]
        if int((bri > max(DM_CONF, 3 * sig)).sum()) >= 2: best = max(best, float(bri.max()))
    return cov, best, nin, app

def outbursts(d):
    """Separate ZTF outbursts (>= 1 mag above the band median, gaps > 60 d between episodes)."""
    if d is None or not len(d): return 0
    n = 0
    for b, g in d.groupby("band"):
        if len(g) < 10: continue
        t = np.sort(g.mjd.values[(np.median(g.mag.values) - g.mag.values) >= 1.0])
        if not len(t): continue
        eps = np.split(t, np.where(np.diff(t) > 60)[0] + 1)
        n = max(n, sum(len(e) >= 2 for e in eps))   # episodes with >= 2 points
    return n

def check(r):
    out = dict(source_id=str(r.source_id))
    z, w, p = ztf(r.ra, r.dec), neowise(r.ra, r.dec), ps1(r.ra, r.dec)
    tpk = float(r.t_peak_mjd) if pd.notna(r.t_peak_mjd) else np.nan
    zc, zdm, zn, za = flare_test(z, tpk); wc, wdm, wn, wa = flare_test(w, tpk)
    nb = outbursts(z)
    out.update(ztf_ok=z is not None, ztf_n=0 if z is None else len(z), ztf_cov=zc, ztf_dm=zdm, ztf_nin=zn, ztf_outbursts=nb,
               wise_ok=w is not None, wise_n=0 if w is None else len(w), wise_cov=wc, wise_dm=wdm, wise_nin=wn,
               ps1_ok=p is not None, ps1_n=0 if p is None else len(p),
               ps1_std=float(p.groupby("band").mag.std().max()) if p is not None and len(p) > 3 else np.nan)
    out.update(ztf_appeared=za, wise_appeared=wa)
    if nb >= 2: v = "RECURRENT"                                   # repeat outbursts: a variable, not a one-off
    elif zdm >= DM_CONF or wdm >= DM_CONF: v = "CONFIRMED"
    elif za or wa: v = "APPEARED"                                 # seen only during the flare window
    elif z is None or w is None: v = "INCOMPLETE"
    elif zc: v = "NOT_SEEN"                                       # ZTF covered the peak; W1 alone never decides
    else: v = "NO_COVERAGE"
    out["xverdict"] = v
    return out

# Controls: SN 2019np (ZTF-era SN Ia, must be CONFIRMED) and the same position with the peak moved
# 3 years away from any flare (must NOT be CONFIRMED). If either control fails, the run stops.
CONTROLS = [dict(source_id="CTRL_SN2019np", ra=157.3415, dec=29.5107, t_peak_mjd=58509.0, expect=True),
            dict(source_id="CTRL_SN2019np_shifted", ra=157.3415, dec=29.5107, t_peak_mjd=59000.0, expect=False)]

def run_controls():
    ok = True
    for c in CONTROLS:
        o = check(pd.Series(c))  # Series attribute access works like the itertuples row
        got = o["xverdict"] == "CONFIRMED"
        log("control", c["source_id"], o["xverdict"], "ztf_dm", o["ztf_dm"], "PASS" if got == c["expect"] else "FAIL")
        ok &= (got == c["expect"])
    return ok

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("inp"); ap.add_argument("out")
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--control", action="store_true"); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if not run_controls():
        log("CONTROL FAILED: stopping before any candidate is checked"); sys.exit(2)
    if a.control: return
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pool_screen import unseal
    P = pd.read_parquet(io.BytesIO(unseal(a.inp, os.environ.get("AGE_KEYFILE"))))
    P = P.iloc[a.shard::a.nshards].reset_index(drop=True)
    log("shard", a.shard, "of", a.nshards, "rows", len(P))
    R = []; t0 = time.monotonic()
    for i, r in enumerate(P.itertuples(index=False)):
        if time.monotonic() - t0 > 255 * 60:      # stay inside the step limit; the rest are rerun later
            R.append(dict(source_id=str(r.source_id), xverdict="INCOMPLETE", err="time budget")); continue
        try: R.append(check(r))
        except Exception as e: R.append(dict(source_id=str(r.source_id), xverdict="INCOMPLETE", err=type(e).__name__))
        if i % 25 == 0: log(i, pd.Series([x["xverdict"] for x in R]).value_counts().to_dict())
        time.sleep(1.0)
    X = pd.DataFrame(R)
    X.to_parquet(f"{a.out}/xsurvey.parquet")          # sealed by the workflow (seal.py), plaintext deleted
    X.xverdict.value_counts().rename_axis("xverdict").reset_index(name="n").to_csv(f"{a.out}/xsurvey_counts.csv", index=False)

if __name__ == "__main__":
    main()
