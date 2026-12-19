"""Channel 21: "is it a supernova at all" score from the Gaia DR4 epoch light curves (PROOF_PLAN deviation m).
Frozen rules (set before any target score is opened):
  Transient flux = epoch flux minus host level (median of transits outside [nondet-30, peak+400]; zero for
  Gaia-alerted controls, whose source is the supernova).  Window W = [nondet-30, peak+300].
  S1 single event : outside W, fewer than 5% of G epochs exceed both 5 sigma and 30% of the peak transient flux
                    (needs >= 10 epochs outside W; controls without a baseline are marked n/a)
  S2 reddening    : BP-RP colour of the transient (epochs with BP and RP flux S/N >= 3, within 10 d of each other)
                    gets redder over [peak, peak+100]: weighted slope > 0 at >= 2 sigma, >= 3 colour points
  S3 decline      : G decline rate over [peak+30, peak+150] between 0.005 and 0.035 mag/day, >= 3 points
  S4 luminosity   : peak absolute G in [-20.5, -15.5] where a spectroscopic host z exists
  Verdict SUPERNOVA-LIKE: S1 not failed AND at least two of S2, S3, S4 pass AND none of S2-S4 fails decisively
  (S2 decisive fail = colour turns bluer at >= 2 sigma; S4 decisive fail = M outside [-22, -13]).
  Validation, scored before targets: sensitivity on typed Gaia-alerted supernovae (controls); false-positive
  proxy on a random sample of the never-vetted 'nuclear' group (flares at galaxy centres, mostly active nuclei).
usage: python snscore.py fit_targets.csv target_files.csv OUTDIR      (env SEARCHCHEV_AGE_KEY for the nuclear sample)
"""
import os, sys, io, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lcfit as L

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)
DM = lambda z: 5 * np.log10(np.maximum(z, 1e-4) * 299792.458 / 70.0 * (1 + z / 2 * (1 - (-0.55))) * 1e5)  # low-z approx, q0=-0.55

def mag(f): return -2.5 * np.log10(f)

def score(row, lc, zspec):
    t0, tnd = float(row.mjd_peak), float(row.mjd_nondet); control = str(row.role).startswith("control")
    W = (lc.mjd >= tnd - 30) & (lc.mjd <= t0 + 300)
    quiet = (lc.mjd < tnd - 30) | (lc.mjd > t0 + 400)
    host = {b: (0.0 if control else float(np.median(lc.flux[quiet & (lc.band == b)])) if (quiet & (lc.band == b)).sum() >= 5 else np.nan)
            for b in ("g", "bp", "rp")}
    if any(np.isnan(v) for v in host.values()): return dict(note="too few quiet transits")
    d = lc.copy(); d["tf"] = d.flux - d.band.map(host)
    g = d[d.band == "g"]; gw = g[W[g.index]]
    if len(gw) < 3: return dict(note="too few flare epochs")
    pk = gw.loc[gw.tf.idxmax()]; fpk = pk.tf; tpk = pk.mjd
    if not fpk > 0: return dict(note="no positive transient flux")
    out = dict(peak_flux=fpk)
    # S1
    go = g[~W[g.index]]
    if control or len(go) < 10: out["S1"] = "n/a"
    else:
        frac = float(((go.tf > 5 * go.err) & (go.tf > 0.3 * fpk)).mean()); out["S1_frac"] = frac
        out["S1"] = "pass" if frac < 0.05 else "fail"
    # S2 colour
    bp = d[(d.band == "bp") & (d.mjd >= tpk) & (d.mjd <= tpk + 100) & (d.tf > 3 * d.err)]
    rp = d[(d.band == "rp") & (d.mjd >= tpk) & (d.mjd <= tpk + 100) & (d.tf > 3 * d.err)]
    pts = []
    for r in bp.itertuples():
        m = rp[np.abs(rp.mjd - r.mjd) <= 10]
        if len(m):
            q = m.iloc[np.argmin(np.abs(m.mjd - r.mjd))]
            c = mag(r.tf) - mag(q.tf); e = 1.0857 * np.hypot(r.err / r.tf, q.err / q.tf); pts.append((r.mjd - tpk, c, e))
    if len(pts) >= 3:
        x, y, e = map(np.array, zip(*pts)); w = 1 / e ** 2
        A = np.vstack([x, np.ones_like(x)]).T; C = np.linalg.inv(A.T @ (A * w[:, None])); b = C @ (A.T @ (w * y))
        s, se = b[0], np.sqrt(C[0, 0]); out.update(S2_slope=s * 100, S2_sig=s / se)
        out["S2"] = "pass" if s / se >= 2 else ("fail_decisive" if s / se <= -2 else "inconclusive")
    else: out["S2"] = "n/a"
    # S3 decline
    late = g[(g.mjd >= tpk + 30) & (g.mjd <= tpk + 150) & (g.tf > 3 * g.err)]
    if len(late) >= 3:
        m = mag(late.tf.values); x = late.mjd.values - tpk; rate = np.polyfit(x, m, 1)[0]; out["S3_rate"] = rate
        out["S3"] = "pass" if 0.005 <= rate <= 0.035 else "fail"
    else: out["S3"] = "n/a"
    # S4 luminosity
    if zspec == zspec and zspec > 0:
        Mpk = mag(fpk) + L.ZP["g"] - DM(zspec); out["S4_M"] = Mpk
        out["S4"] = "pass" if -20.5 <= Mpk <= -15.5 else ("fail_decisive" if not (-22 <= Mpk <= -13) else "fail")
    else: out["S4"] = "n/a"
    passes = sum(out.get(k) == "pass" for k in ("S2", "S3", "S4"))
    decisive = any(str(out.get(k, "")).startswith("fail_decisive") for k in ("S2", "S4"))
    out["verdict"] = "SUPERNOVA-LIKE" if out["S1"] != "fail" and passes >= 2 and not decisive else (
        "NOT-SN-LIKE" if out["S1"] == "fail" or decisive else "UNDECIDED")
    return out

def main():
    T = pd.read_csv(sys.argv[1], dtype={"source_id": str}); F = pd.read_csv(sys.argv[2], dtype={"source_id": str})
    Z = pd.read_csv("archsn/host_z.csv", dtype={"source_id": str})
    zmap = dict(zip(Z.source_id, Z.z)); fmap = dict(zip(F.source_id, F.file)); out = sys.argv[3]; os.makedirs(out, exist_ok=True)
    # nuclear-group sample (private): 60 random flares at galaxy centres
    try:
        from pyrage import x25519, decrypt
        k = x25519.Identity.from_str(os.environ["SEARCHCHEV_AGE_KEY"].strip())
        P = pd.read_parquet(io.BytesIO(decrypt(open("archsn/private/pool.parquet.age", "rb").read(), [k])))
        N = P[P.group == "nuclear"].sample(60, random_state=1)
        Nrows = pd.DataFrame(dict(source_id=N.source_id.astype("int64").astype(str), tns_name="nuclear-sample", role="nuclear",
                                  mjd_nondet=N.t_peak + 55197.0 - 60, mjd_peak=N.t_peak + 55197.0, z=np.nan))
        for s, f in zip(Nrows.source_id, N.file): fmap[s] = f
        T = pd.concat([T, Nrows], ignore_index=True)
    except Exception as e:
        log("nuclear sample unavailable:", type(e).__name__)
    rows = []
    for r in T.itertuples():
        try:
            fn = fmap.get(r.source_id) or L.file_for(r.source_id)
            res = score(r, L.light_curve(r.source_id, fn), zmap.get(r.source_id, r.z if r.role.startswith("control") else np.nan)) if fn else dict(note="no file")
        except Exception as e:
            res = dict(note=f"ERROR {type(e).__name__}")
        res.update(source_id=r.source_id, tns_name=r.tns_name, role=r.role); rows.append(res)
        log(r.role, "(sealed)" if r.role in ("target", "nuclear") else (r.tns_name, res.get("verdict"), res.get("note", "")))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(out, "fits.csv"), index=False)
    if "verdict" in R:  # aggregate only, logged (a gate csv in OUTDIR would trip split_fits' unsealed-file check)
        g = R[R.role != "target"].groupby(R.role.str.replace("control_.*", "control_SN", regex=True)).verdict.value_counts().unstack(fill_value=0)
        log("\n" + g.to_string())

if __name__ == "__main__":
    main()
