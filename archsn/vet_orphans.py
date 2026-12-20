#!/usr/bin/env python3
"""Vet TNS-clear orphan flares before TNS filing (runs on GitHub Actions; private in, sealed out).

Input : private/orphan_survivors.parquet.age  (pool screen rows + tns_browser from the user's-browser TNS match)
Select: tns_browser == 'clear', every catalogue check passed (tns_ok aside), dmag >= 1.5, a host within the screen radius.
Per object (Gaia DR4 epoch photometry, G band):
  baseline   = median G of transits more than 120 d from the brightest transit; rms_base = robust scatter
  flare_n    = transits brighter than baseline by >= 0.75 mag;  span = first..last such transit (days)
  episodes   = groups of bright transits separated by > 90 d     (a real supernova/TDE has one)
  pre, post  = transits outside the window that are >= 0.75 mag above baseline (should be none)
  colour     = BP-RP at the brightest transit with both bands, if any
  PS1        = Pan-STARRS DR2 mean object within 2" (host), with extendedness iPSF-iKron
Verdict:
  GOOD  flare_n >= 3, span >= 10 d, episodes == 1, pre+post == 0, rms_base <= 0.25 mag, peak rise >= 1.5 mag
  HOLD  otherwise (reason recorded)
Outputs (sealed with SEAL_RECIPIENT): vet.parquet.age, lightcurves.tar.age (PNG, no coordinates printed);
published in clear: vet_counts.csv only.
"""
import os, sys, io, json, time, tarfile, argparse
import numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.dirname(__file__))
import lcfit
from pool_screen import unseal

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

ZP_G = 25.6874
def mag(f): return ZP_G - 2.5 * np.log10(np.clip(f, 1e-6, None))

def ps1(ra, dec, tries=3):
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
    for k in range(tries):
        try:
            r = requests.get(url, params=dict(ra=ra, dec=dec, radius=2.0 / 3600, nDetections__gte=1,
                                              columns="[objID,raMean,decMean,iMeanPSFMag,iMeanKronMag,rMeanPSFMag]"), timeout=60)
            if r.status_code == 200:
                if not r.text.strip(): return 0, np.nan, np.nan
                t = pd.read_csv(io.StringIO(r.text))
                if not len(t): return 0, np.nan, np.nan
                t = t.replace(-999, np.nan)
                ext = (t.iMeanPSFMag - t.iMeanKronMag).max()
                return len(t), float(np.nanmin(t.rMeanPSFMag)) if t.rMeanPSFMag.notna().any() else np.nan, float(ext) if pd.notna(ext) else np.nan
        except Exception as e:
            log("  ps1", type(e).__name__)
        time.sleep(5 * (k + 1))
    return -1, np.nan, np.nan

def vet_one(r):
    out = dict(row=int(r.name))
    try:
        return _vet_one(r, out)
    except Exception as e:
        out.update(verdict="HOLD", reason="error: " + type(e).__name__); return out, None

def _vet_one(r, out):
    try:
        lc = lcfit.light_curve(r.source_id, r.file)
    except Exception as e:
        out.update(verdict="HOLD", reason="no light curve: " + type(e).__name__); return out, None
    g = lc[lc.band == "g"].sort_values("mjd")
    if len(g) < 8:
        out.update(verdict="HOLD", reason=f"only {len(g)} G transits"); return out, lc
    t = g.mjd.values; m = mag(g.flux.values)
    tpk0 = t[np.argmin(m)]                      # window: +-120 d around the brightest G transit
    outside = np.abs(t - tpk0) > 120.0
    base_pool = m[outside] if outside.sum() >= 5 else m
    base = np.median(base_pool); rms = 1.4826 * np.median(np.abs(base_pool - base))
    bright = (base - m) >= 0.75
    tb = t[bright]
    episodes = 0 if not len(tb) else 1 + int((np.diff(tb) > 90).sum())
    prepost = int((bright & outside).sum())
    span = float(tb.max() - tb.min()) if len(tb) else 0.0
    rise = float(base - m.min())
    col = np.nan
    bp, rp = lc[lc.band == "bp"], lc[lc.band == "rp"]
    if len(bp) and len(rp):
        tpk = t[np.argmin(m)]
        b1 = bp.iloc[(bp.mjd - tpk).abs().argsort()[:1]]; r1 = rp.iloc[(rp.mjd - tpk).abs().argsort()[:1]]
        if abs(b1.mjd.values[0] - tpk) < 1 and abs(r1.mjd.values[0] - tpk) < 1:
            col = float((25.3385 - 2.5 * np.log10(max(b1.flux.values[0], 1e-6))) - (24.7479 - 2.5 * np.log10(max(r1.flux.values[0], 1e-6))))
    n_ps1, ps1_r, ps1_ext = ps1(float(r.ra), float(r.dec))
    out.update(n_g=len(g), baseline=round(base, 3), rms_base=round(rms, 3), rise=round(rise, 3), flare_n=int(bright.sum()),
               span=round(span, 1), episodes=episodes, prepost=prepost, bp_rp_peak=col, ps1_n=n_ps1, ps1_r=ps1_r, ps1_ext=ps1_ext,
               t_peak_mjd=float(t[np.argmin(m)]))
    why = []
    if out["flare_n"] < 3: why.append("fewer than 3 bright transits")
    if span < 10: why.append("flare shorter than 10 d")
    if episodes != 1: why.append(f"{episodes} separate episodes")
    if prepost: why.append(f"{prepost} bright transits outside the flare")
    if rms > 0.25: why.append(f"noisy baseline ({rms:.2f} mag)")
    if rise < 1.5: why.append(f"rise only {rise:.2f} mag")
    out.update(verdict="GOOD" if not why else "HOLD", reason="; ".join(why))
    return out, lc

def plot(lc, out, path):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 3.2))
    for b, c in (("g", "k"), ("bp", "b"), ("rp", "r")):
        d = lc[lc.band == b]
        if len(d): ax.plot(d.mjd, mag(d.flux) if b == "g" else (25.3385 if b == "bp" else 24.7479) - 2.5 * np.log10(np.clip(d.flux, 1e-6, None)), ".", c=c, ms=4, label=b)
    ax.invert_yaxis(); ax.set_xlabel("MJD"); ax.set_ylabel("mag"); ax.legend(fontsize=7)
    ax.set_title(f"row {out['row']}  {out['verdict']}  rise {out.get('rise', 0)}  {out.get('reason', '')[:60]}", fontsize=7)
    fig.tight_layout(); fig.savefig(path, dpi=90); plt.close(fig)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("inp"); ap.add_argument("outdir")
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--min-dmag", type=float, default=float(os.environ.get("VET_MIN_DMAG", 1.5)))
    ap.add_argument("--any-host", action="store_true", default=os.environ.get("VET_ANY_HOST") == "1")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    P = pd.read_parquet(io.BytesIO(unseal(a.inp, os.environ.get("AGE_KEYFILE"))))
    oks = [c for c in P.columns if c.endswith("_ok") and c != "tns_ok"]
    sel = (P.tns_browser == "clear") & P[oks].fillna(False).astype(bool).all(axis=1) \
          & (pd.to_numeric(P.dmag, errors="coerce") >= a.min_dmag) & (P.host_sep.notna() | a.any_host)
    S = P[sel]
    if os.environ.get("VET_SKIP_DONE") == "1":   # skip rows already vetted (strongest tier: dmag>=1.5 with host)
        S = S[~((pd.to_numeric(S.dmag, errors="coerce") >= 1.5) & S.host_sep.notna())]
    S = S.iloc[a.shard::a.nshards]
    log("selected", int(sel.sum()), "| this shard", len(S))
    rows, pngdir = [], os.path.join(a.outdir, "png"); os.makedirs(pngdir, exist_ok=True)
    for _, r in S.iterrows():
        o, lc = vet_one(r); rows.append(o)
        if lc is not None:
            try: plot(lc, o, os.path.join(pngdir, f"row{o['row']}.png"))
            except Exception as e: log("  plot", type(e).__name__)
    V = pd.DataFrame(rows)
    V.to_parquet(os.path.join(a.outdir, "vet.parquet"))
    with tarfile.open(os.path.join(a.outdir, "lightcurves.tar"), "w") as tf: tf.add(pngdir, arcname="png")
    c = V.verdict.value_counts().rename_axis("verdict").reset_index(name="n") if len(V) else pd.DataFrame(columns=["verdict", "n"])
    c.to_csv(os.path.join(a.outdir, "vet_counts.csv"), index=False)
    log("done", c.to_dict("records"))

if __name__ == "__main__":
    main()
