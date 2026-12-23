#!/usr/bin/env python3
"""Gaia DR4 per-CCD check of Gaia DR4 flare candidates (SearchChev channel 21).

Each Gaia transit crosses up to 9 astrometric-field (AF) CCDs. A real flare raises the flux in (nearly) every AF CCD
of a transit; a cosmic ray or processing glitch raises one or two. Gaia also sees each source through two fields of
view about 106 min apart, so a real flare lasting more than a few hours appears in successive transits.
Data: ESA DataLink RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD (af_obs_time, af_flux per transit).

Per candidate (source_id, t_peak_mjd):
  baseline transits: |t - t_peak| > 150 d.  Per-CCD noise sigma_ccd = 1.4826 MAD of baseline CCD fluxes about the
  baseline median (floor 2% of the median).  A flare transit (|t - t_peak| <= 60 d) is "lifted" when its median AF
  flux exceeds the baseline median by >= 5 sigma_ccd / sqrt(n_ccd); n_up = number of its CCDs above median + 3 sigma_ccd.
  consistent transit: lifted and n_up >= 0.75 * n_valid_ccd (n_valid_ccd >= 6);  glitch transit: some CCD above
  median + 5 sigma_ccd while n_up <= 2.
Verdicts:
  CCD_REAL      >= 2 consistent transits, spread over >= 1 day (or over two fields of view and SkyBoT finds no
                known asteroid within 10" at the flare epoch)
  ASTEROID      lifted transits span < 1 day and SkyBoT finds a known asteroid within 10"
  CCD_GLITCH    no consistent transit and >= 1 glitch transit
  CCD_WEAK      anything else with usable data
  CCD_NO_DATA   fewer than 5 baseline or 1 flare transits
  INCOMPLETE    download failed after retries (rerun; never counted as a result)
Controls (must pass or the run stops): AT 2017kjm at its peak -> CCD_REAL; same source at a quiet date -> not CCD_REAL.
usage: python archsn/ccdcheck.py IN.parquet.age OUTDIR [--shard I --nshards N] [--control]
"""
import argparse, io, os, sys, time
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse

URL = "https://gea.esac.esa.int/data-server/data"
def log(*a): print(*a, file=sys.stderr, flush=True)

def fetch(sid, tries=3):
    for k in range(tries):
        try:
            r = requests.get(URL, params={"RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY_CCD", "ID": str(sid), "RELEASE": "Gaia DR4", "FORMAT": "votable"}, timeout=120)
            if r.status_code == 200:
                if r.content.lstrip()[:5] == b"<?xml" and b"<VOTABLE" in r.content[:2000]: return r.content
        except Exception: pass
        time.sleep(5 * (k + 1))
    return None

def skybot(ra, dec, mjd):
    """Closest known solar-system object (arcsec) seen from Gaia (MPC code 258) at the epoch; inf if none; None if unknown."""
    for k in range(3):
        try:
            r = requests.get("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                             params={"-ep": mjd + 2400000.5, "-ra": ra, "-dec": dec, "-rs": 30, "-mime": "text", "-output": "object", "-observer": "258"}, timeout=60)
            if r.status_code == 204: return np.inf
            if r.status_code == 200 and "d(arcsec)" in r.text:
                d = [float(l.split("|")[-1]) for l in r.text.splitlines() if l.strip() and not l.startswith("#") and len(l.split("|")) >= 8]
                return min(d) if d else np.inf
        except Exception: pass
        time.sleep(5 * (k + 1))
    return None

def orphan_verdict(rows, tp, ra, dec, o, base=()):
    """No usable baseline (<5 transits outside +-150 d): judge the event transits on their own.
    Event window |t - tp| <= 150 d. A transit is CONSISTENT when >=6 AF CCDs measured it, its median flux is
    positive, the CCD-to-CCD robust relative scatter is <= 0.25, no CCD exceeds 3x the median, and >=6 CCDs lie
    within +-50% of the median. A transit is a GLITCH when a CCD exceeds 3x the median (flux on one or two CCDs).
    CCD_REAL_ORPHAN needs >=2 consistent transits AND the brightest event transit (the peak) among them; a glitch
    at the peak gives CCD_GLITCH. If 1-4 baseline transits exist and the peak is < 1.3x their median, CCD_WEAK."""
    ev = [(t, f) for t, f in rows if abs(t - tp) <= 150]
    o.update(mode="orphan", n_flare=len(ev))
    if len(ev) < 1: o["ccd_verdict"] = "CCD_NO_DATA"; return o
    pk_t, pk_f = max(ev, key=lambda x: np.mean(x[1]))
    cons, glit = [], 0
    for t, f in ev:
        med = np.median(f)
        if med <= 0:
            if np.sum(f > 0) <= 2 and np.max(f) > 0: glit += 1
            continue
        rs = 1.4826 * np.median(np.abs(f - med)) / med
        if len(f) >= 6 and rs <= 0.25 and np.max(f) <= 3 * med and np.sum(np.abs(f / med - 1) <= 0.5) >= 6: cons.append(t)
        elif np.max(f) > 3 * med: glit += 1
    span = (max(cons) - min(cons)) if cons else 0.0
    o.update(n_consistent=len(cons), n_glitch=glit, lift_span_d=float(span), peak_consistent=bool(pk_t in cons))
    if cons:
        d = skybot(ra, dec, pk_t); o["skybot_sep"] = d
        if d is None: o["ccd_verdict"] = "INCOMPLETE"; o["err"] = "skybot"; return o
        if d <= 10 and span < 1.0: o["ccd_verdict"] = "ASTEROID"; return o
    if len(base) and np.mean(pk_f) < 1.3 * np.median(np.concatenate(base)): o["ccd_verdict"] = "CCD_WEAK"; return o
    if len(cons) >= 2 and pk_t in cons: o["ccd_verdict"] = "CCD_REAL_ORPHAN"
    elif glit >= 1 and pk_t not in cons: o["ccd_verdict"] = "CCD_GLITCH"
    else: o["ccd_verdict"] = "CCD_WEAK"
    return o

def rows_of(xml):
    T = parse(io.BytesIO(xml)).get_first_table().to_table()
    rows = []
    for r in T:
        t = np.ma.filled(np.ma.asarray(r["af_obs_time"], float), np.nan); f = np.ma.filled(np.ma.asarray(r["af_flux"], float), np.nan)
        ok = np.isfinite(t) & np.isfinite(f)
        if ok.sum() < 3: continue
        rows.append((float(np.nanmedian(t[ok])) + 55197.0, f[ok]))
    return rows

def analyse(xml, tp, ra, dec, mutate=None):
    rows = rows_of(xml)
    if mutate: rows = mutate(rows)
    o = dict(n_tr=len(rows))
    base = [f for t, f in rows if abs(t - tp) > 150]; fl = [(t, f) for t, f in rows if abs(t - tp) <= 60]
    o.update(n_base=len(base), n_flare=len(fl))
    if len(base) < 5: return orphan_verdict(rows, tp, ra, dec, o, base)
    if len(fl) < 1: o["ccd_verdict"] = "CCD_NO_DATA"; return o
    allb = np.concatenate(base); med = np.median(allb)
    sig = max(1.4826 * np.median(np.abs(allb - med)), 0.02 * abs(med), 1e-6)
    cons, glit, lifted = [], 0, []
    for t, f in fl:
        nv = len(f); up = int(np.sum(f > med + 3 * sig))
        if np.median(f) - med >= 5 * sig / np.sqrt(nv):
            lifted.append(t)
            if nv >= 6 and up >= 0.75 * nv: cons.append(t)
        elif np.any(f > med + 5 * sig) and up <= 2: glit += 1
    o.update(n_consistent=len(cons), n_lifted=len(lifted), n_glitch=glit, sig_rel=float(sig / abs(med)) if med else np.nan)
    span = (max(lifted) - min(lifted)) if lifted else 0.0; o["lift_span_d"] = float(span)
    if lifted and span < 1.0:
        d = skybot(ra, dec, lifted[0]); o["skybot_sep"] = d
        if d is None: o["ccd_verdict"] = "INCOMPLETE"; o["err"] = "skybot"; return o
        if d <= 10: o["ccd_verdict"] = "ASTEROID"; return o
    if len(cons) >= 2: o["ccd_verdict"] = "CCD_REAL"
    elif glit >= 1 and not cons: o["ccd_verdict"] = "CCD_GLITCH"
    else: o["ccd_verdict"] = "CCD_WEAK"
    return o

def check(sid, tp, ra, dec, mutate=None):
    x = fetch(sid)
    if x is None: return dict(source_id=str(sid), ccd_verdict="INCOMPLETE")
    if not x: return dict(source_id=str(sid), ccd_verdict="CCD_NO_DATA", n_tr=0)
    o = analyse(x, float(tp), ra, dec, mutate); o["source_id"] = str(sid); return o

def _single_ccd(rows):
    # planted failure: keep each transit's flux on ONE CCD only, others at 2% of it (single-CCD artefact)
    out = []
    for t, f in rows:
        g = np.full_like(f, 0.02 * np.max(f)); g[0] = np.max(f); out.append((t, g))
    return out

def _peak_glitch(rows):
    # planted failure 2: only the brightest transit is corrupted (flux on one CCD); other transits untouched
    i = max(range(len(rows)), key=lambda k: np.mean(rows[k][1])); out = list(rows); t, f = rows[i]
    g = np.full_like(f, 0.02 * np.max(f)); g[0] = 5 * np.max(f); out[i] = (t, g); return out

CONTROLS = [("1664434796548366848", 58010.95, 204.666795, 61.749227, True), ("1664434796548366848", 57250.0, 204.666795, 61.749227, False)]
# orphan controls: AT 2017kjz (filed, per-CCD verified by hand) must be CCD_REAL_ORPHAN; the same data with the
# flux planted on a single CCD must NOT be.
ORPHAN_CONTROLS = [("2896625007849208960", 58031.8, 94.875242, -29.931468, None, True),
                   ("2896625007849208960", 58031.8, 94.875242, -29.931468, _single_ccd, False),
                   ("2896625007849208960", 58031.8, 94.875242, -29.931468, _peak_glitch, False)]
def run_controls():
    ok = True
    for sid, tp, ra, dec, want in CONTROLS:
        for _ in range(5):
            o = check(sid, tp, ra, dec)
            if o["ccd_verdict"] != "INCOMPLETE": break
            time.sleep(120)
        got = o["ccd_verdict"] == "CCD_REAL"; log("control", tp, o["ccd_verdict"], o.get("n_consistent"), "PASS" if got == want else "FAIL"); ok &= got == want
    for sid, tp, ra, dec, mut, want in ORPHAN_CONTROLS:
        for _ in range(5):
            o = check(sid, tp, ra, dec, mut)
            if o["ccd_verdict"] != "INCOMPLETE": break
            time.sleep(120)
        got = o["ccd_verdict"] == ("CCD_REAL_ORPHAN" if want else "CCD_GLITCH") and o.get("mode") == "orphan"
        log("orphan control", mut.__name__ if mut else "real", o["ccd_verdict"], o.get("n_consistent"), "PASS" if got else "FAIL"); ok &= got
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
        if time.monotonic() - t0 > 255 * 60: R.append(dict(source_id=str(r.source_id), ccd_verdict="INCOMPLETE", err="time budget")); continue
        if not np.isfinite(r.t_peak_mjd): R.append(dict(source_id=str(r.source_id), ccd_verdict="CCD_NO_DATA", err="no peak time")); continue
        try: R.append(check(r.source_id, r.t_peak_mjd, r.ra, r.dec))
        except Exception as e: R.append(dict(source_id=str(r.source_id), ccd_verdict="INCOMPLETE", err=type(e).__name__))
        if i % 25 == 0: log(i, pd.Series([x["ccd_verdict"] for x in R]).value_counts().to_dict())
        time.sleep(0.5)
    X = pd.DataFrame(R); X.to_parquet(f"{a.out}/ccdcheck.parquet")
    X.ccd_verdict.value_counts().rename_axis("ccd_verdict").reset_index(name="n").to_csv(f"{a.out}/ccdcheck_counts.csv", index=False)

if __name__ == "__main__":
    main()
