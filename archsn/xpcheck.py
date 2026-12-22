#!/usr/bin/env python3
"""Gaia DR4 epoch BP/RP (XP) check of Gaia DR4 flare candidates (SearchChev channel 21).

Gaia's BP and RP photometers are independent of the G-band astrometric field that produced the flare light curve.
A real flare must raise the integrated BP and RP flux at the same transits; a G-band artefact does not.
For each candidate (source_id, t_peak_mjd) this script downloads the epoch XP spectra (ESA DataLink,
RETRIEVAL_TYPE=EPOCH_SPECTRUM_XP), honours Gaia's masked samples, keeps only transits with the gate/window
configuration most common near the peak, and compares each flare-window transit with the median baseline spectrum.

Per band:  excess(transit) = sum(flux) / sum(baseline median) - 1 ;  sigma = 1.4826 * MAD(excess of baseline transits)
Verdicts:
  XP_CONFIRMED  >= 2 flare-window transits (|t - t_peak| <= 60 d) with BP AND RP excess both >= 5 sigma
  XP_WEAK       >= 1 such transit, or BP and RP both >= 3 sigma on >= 2 transits
  XP_NOT_SEEN   >= 2 usable flare-window transits and neither rule met
  XP_NO_DATA    fewer than 2 usable flare-window transits or fewer than 5 baseline transits
  INCOMPLETE    download failed after retries (rerun; never counted as NOT_SEEN)
Also recorded: colour of the excess at peak (-2.5 log10(bp_excess/rp_excess); negative = bluer than the host),
the same ~30 d later, and the drop in BP excess over that interval.
Controls (must pass or the run stops): AT 2017kjm (Gaia DR4 1664434796548366848) at its peak must be XP_CONFIRMED;
the same source with the peak moved to a quiet date must not be.
usage: python archsn/xpcheck.py IN.parquet.age OUTDIR [--shard I --nshards N] [--control]
"""
import argparse, io, os, sys, time
from collections import Counter
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse

URL = "https://gea.esac.esa.int/data-server/data"
GRID = np.arange(15, 45, 0.5)
WIN, BASE_GAP = 60.0, 150.0
def log(*a): print(*a, file=sys.stderr, flush=True)

def fetch(sid, tries=3):
    for k in range(tries):
        try:
            r = requests.get(URL, params={"RETRIEVAL_TYPE": "EPOCH_SPECTRUM_XP", "ID": str(sid), "RELEASE": "Gaia DR4", "FORMAT": "votable"}, timeout=120)
            if r.status_code == 200:
                if r.content.lstrip()[:5] == b"<?xml" and b"<VOTABLE" in r.content[:2000]: return r.content
                if not r.content.strip(): return b""      # empty reply = no XP data; anything else retries
        except Exception: pass
        time.sleep(5 * (k + 1))
    return None

def transits(xml):
    T = parse(io.BytesIO(xml)).get_first_table().to_table()
    out = []
    for r in T:
        t = r["bp_obs_time"]
        if t is None or not np.isfinite(t): continue
        sp = {}
        for b in ("bp", "rp"):
            p = np.asarray(r[f"{b}_pseudo_wavelength"], float); fl = np.asarray(r[f"{b}_flux"], float)
            if p.size < 10: sp = None; break
            ok = np.isfinite(fl) & np.isfinite(p)
            m = r[f"{b}_masked_samples"]; m = np.asarray(m if m is not None else [], int); m = m[(m >= 0) & (m < ok.size)]; ok[m] = False
            if ok.sum() < 30: sp = None; break
            sp[b] = (np.interp(GRID, p[ok], fl[ok], left=np.nan, right=np.nan), int(r[f"{b}_gate"]))
        if sp: out.append(dict(t=float(t) + 55197.0, bp=sp["bp"][0], rp=sp["rp"][0], cfg=(sp["bp"][1], sp["rp"][1], int(r["window_class"]))))
    return out

def analyse(tr, tp):
    o = dict(n_tr=len(tr))
    near = [x for x in tr if abs(x["t"] - tp) <= WIN]
    if len(near) < 2: o["xp_verdict"] = "XP_NO_DATA"; return o
    cfg = Counter(x["cfg"] for x in near).most_common(1)[0][0]
    tr = [x for x in tr if x["cfg"] == cfg]
    base = [x for x in tr if abs(x["t"] - tp) > BASE_GAP]; fl = [x for x in tr if abs(x["t"] - tp) <= WIN]
    o.update(n_base=len(base), n_flare=len(fl))
    if len(base) < 5 or len(fl) < 2: o["xp_verdict"] = "XP_NO_DATA"; return o
    res = {}
    for b in ("bp", "rp"):
        hb = np.nanmedian(np.array([x[b] for x in base]), axis=0)
        good = np.isfinite(hb) & (hb > 0)
        if good.sum() < 20: o["xp_verdict"] = "XP_NO_DATA"; return o
        tot = np.sum(hb[good])
        ex = lambda x: np.nansum(np.where(good, x[b], np.nan)) / tot - 1
        eb = np.array([ex(x) for x in base]); sig = max(1.4826 * np.median(np.abs(eb - np.median(eb))) * (1 + 4 / len(eb)), 0.02)
        res[b] = (np.array([ex(x) for x in fl]), sig)
    tf = np.array([x["t"] for x in fl])
    zb, zr = res["bp"][0] / res["bp"][1], res["rp"][0] / res["rp"][1]
    n5 = int(np.sum((zb >= 5) & (zr >= 5))); n3 = int(np.sum((zb >= 3) & (zr >= 3)))
    o.update(sig_bp=res["bp"][1], sig_rp=res["rp"][1], n5=n5, n3=n3, zbp_max=float(zb.max()), zrp_max=float(zr.max()))
    k = int(np.argmax(res["bp"][0] + res["rp"][0])); eb0, er0 = res["bp"][0][k], res["rp"][0][k]
    o.update(t_xp_peak=float(tf[k]), bp_ex_peak=float(eb0), rp_ex_peak=float(er0),
             col_peak=float(-2.5 * np.log10(eb0 / er0)) if eb0 > 0 and er0 > 0 else np.nan)
    later = np.where((tf - tf[k] >= 20) & (tf - tf[k] <= 45))[0]
    if len(later):
        j = later[0]; eb1, er1 = res["bp"][0][j], res["rp"][0][j]
        o.update(dt_late=float(tf[j] - tf[k]), bp_ex_late=float(eb1), rp_ex_late=float(er1),
                 col_late=float(-2.5 * np.log10(eb1 / er1)) if eb1 > 0 and er1 > 0 else np.nan)
    o["xp_verdict"] = "XP_CONFIRMED" if n5 >= 2 else ("XP_WEAK" if (n5 >= 1 or n3 >= 2) else "XP_NOT_SEEN")
    return o

def check(sid, tp):
    x = fetch(sid)
    if x is None: return dict(source_id=str(sid), xp_verdict="INCOMPLETE")
    if not x: return dict(source_id=str(sid), xp_verdict="XP_NO_DATA", n_tr=0)
    o = analyse(transits(x), float(tp)); o["source_id"] = str(sid); return o

CONTROLS = [("1664434796548366848", 58010.95, True), ("1664434796548366848", 57250.0, False)]
def run_controls():
    ok = True
    for sid, tp, want in CONTROLS:
        for _ in range(5):
            o = check(sid, tp)
            if o["xp_verdict"] != "INCOMPLETE": break
            time.sleep(120)
        got = o["xp_verdict"] == "XP_CONFIRMED"
        log("control", tp, o["xp_verdict"], "PASS" if got == want else "FAIL"); ok &= got == want
    return ok

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("inp"); ap.add_argument("out")
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--control", action="store_true"); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if not run_controls(): log("CONTROL FAILED: stopping"); sys.exit(2)
    if a.control: return
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pool_screen import unseal
    P = pd.read_parquet(io.BytesIO(unseal(a.inp, os.environ.get("AGE_KEYFILE"))))
    P = P.iloc[a.shard::a.nshards].reset_index(drop=True); log("shard", a.shard, "rows", len(P))
    R, t0 = [], time.monotonic()
    for i, r in enumerate(P.itertuples(index=False)):
        if time.monotonic() - t0 > 255 * 60: R.append(dict(source_id=str(r.source_id), xp_verdict="INCOMPLETE", err="time budget")); continue
        if not np.isfinite(r.t_peak_mjd): R.append(dict(source_id=str(r.source_id), xp_verdict="XP_NO_DATA", err="no peak time")); continue
        try: R.append(check(r.source_id, r.t_peak_mjd))
        except Exception as e: R.append(dict(source_id=str(r.source_id), xp_verdict="INCOMPLETE", err=type(e).__name__))
        if i % 25 == 0: log(i, pd.Series([x["xp_verdict"] for x in R]).value_counts().to_dict())
        time.sleep(0.5)
    X = pd.DataFrame(R); X.to_parquet(f"{a.out}/xpcheck.parquet")
    X.xp_verdict.value_counts().rename_axis("xp_verdict").reset_index(name="n").to_csv(f"{a.out}/xpcheck_counts.csv", index=False)

if __name__ == "__main__":
    main()
