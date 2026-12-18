"""SearchChev channel 21, gate G-inj of PROOF_PLAN.md: sets the transient S/N above which a Gaia XP type is claimed.

Template supernovae of known type (Ia, IIP, IIL, IIn, Ibc) are injected into REAL Gaia DR4 epoch BP/RP spectra of quiet
galaxies, through the same forward model xpfit.py fits with (samples = M_e @ coefficients, coefficients = GaiaXPy
kernel @ SED), and the injected sources are then run through xpfit.fit_epochs, the unchanged decision chain.

Hosts: every source in TARGETS.csv (the 42 targets and the controls), using ONLY its quiet transits, i.e. outside
[mjd_nondet, mjd_peak + 400] (the window xpfit.py itself keeps out of the host model).  No target flare transit is read,
so running this before the targets are unsealed reveals nothing about them.
Per injection: type uniform over the five; peak contrast dmag drawn from the targets' own contrasts (CONTRAST.csv,
column dmag, public TNS values); redshift = the host's own z when it has one (fixed if spectroscopic, searched +-0.05
otherwise, as for the targets), else drawn from the targets' host redshifts and searched over the full grid (as for
targets without z).  Peak time: a quiet transit time plus U(-10, 10) d.  Light curve: the template's own flux evolution
(zero outside the template's phase range).  Selection: an injection counts only if the detector could have found it,
i.e. >= 3 transits brighter than the host by 0.3 mag (the FROZEN.md flare threshold); mjd_nondet is the last transit
before the first of them and mjd_peak the brightest one, exactly as report_data.py derives them for the targets.
Noise: added flux gets Poisson-like extra variance sigma^2 * inj/host per sample (an upper bound: it assumes the
samples are source-noise limited), drawn and added to the data, and the errors are inflated to match.

Gate value: the lowest S/N s such that, for every s' >= s, >= 90% of the injections classified (Delta chi^2 >= 25
between families, II = IIP+IIL+IIn pooled, as gates_xp.py) with S/N >= s' have the injected family, with >= 20 of them.
usage: python inject_xp.py TARGETS.csv XPDIR CALIB.h5 CONTRAST.csv OUTDIR [BUDGET_SECONDS] [MAX_INJ]
Output: OUTDIR/inject_xp.csv (one row per injection), OUTDIR/gate_inj.json."""
import os, sys, time, json, copy
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xpfit as X

INJ_TYPES = ["Ia", "IIP", "IIL", "IIn", "Ibc"]
FAM = {"Ia": "Ia", "IIP": "II", "IIL": "II", "IIn": "II", "Ibc": "Ibc", "hot": "hot"}
DET = 10 ** (0.4 * 0.3) - 1                 # flux ratio of a 0.3 mag brightening (detector threshold)

def lc_flux(T, phase, z):
    """Template flux integrated over the XP range at rest-frame phase from V max (0 outside the template)."""
    X.template_peak(T); s = X._src[T]; ph = phase + X._tpk[T]
    if not (s.minphase() <= ph <= s.maxphase()): return 0.0
    rest = X.WAVE * 10.0 / (1 + z); ok = (rest > s.minwave()) & (rest < s.maxwave())
    return float(np.clip(np.nan_to_num(s.flux(ph, rest[ok])), 0, None).sum())

def sample_sum(e, cb, cr): return float(np.sum(X.design(e, cb, cr)))

def inject_one(Eq, cb_h, cr_h, T, z, dmag, rng):
    """Return (E_injected, mjd_nondet, mjd_peak, n_detected) or None if the injection would not be detected."""
    t = np.array([e["mjd"] for e in Eq])
    tp = float(rng.choice(t)) + rng.uniform(-10, 10)
    ph = (t - tp) / (1 + z)
    L = np.array([lc_flux(T, p, z) for p in ph])
    Lpk = max(lc_flux(T, p, z) for p in np.arange(-5, 5.01, 0.5))
    if Lpk <= 0 or not (L > 0).any(): return None
    ratio = (10 ** (0.4 * dmag) - 1) * L / Lpk        # injected / host flux per transit
    det = ratio >= DET
    if det.sum() < 3: return None
    k0 = int(np.flatnonzero(det)[0]); kp = int(np.argmax(ratio))
    pre = np.flatnonzero(t < t[k0] - 0.5)
    if not len(pre): return None
    E = []
    for i, e in enumerate(Eq):
        e2 = dict(tid=e["tid"], mjd=e["mjd"], M=e["M"], y=[y.copy() for y in e["y"]], w=[w.copy() for w in e["w"]])
        if ratio[i] > 0:
            cT = X.coeffs([(0, X.sed(T, ph[i], z))])[0]
            h = X.design(e, cb_h, cr_h); inj = X.design(e, *cT)
            a = ratio[i] * np.sum(h) / max(np.sum(inj), 1e-30); inj = a * inj
            y, w = X.yw(e); sig = 1 / w
            extra = sig ** 2 * np.clip(inj / np.maximum(np.abs(h), 1e-3 * np.abs(h).max()), 0, 100)
            ynew = y + inj + rng.normal(0, np.sqrt(extra)); wnew = 1 / np.sqrt(sig ** 2 + extra)
            n = 0; e2["y"], e2["w"] = [], []
            for yb in e["y"]:
                m = len(yb); e2["y"].append(ynew[n:n + m]); e2["w"].append(wnew[n:n + m]); n += m
        E.append(e2)
    return E, float(t[pre[-1]]), float(t[kp]), int(det.sum())

def score(R):
    cl = R[R.classified]
    thr = None; levels = sorted(R.snr.dropna().unique())[::-1]
    ok_all = True
    for s in levels:                       # walk down in S/N; stop at the first level where the cumulative test fails
        sub = cl[cl.snr >= s]
        if len(sub) < 20: continue
        if (sub.best == sub.truth).mean() >= 0.9 and ok_all: thr = float(s)
        else: ok_all = False
    bins = {}
    for lo, hi in [(0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 1e9)]:
        b = R[(R.snr >= lo) & (R.snr < hi)]; c = b[b.classified]
        bins[f"{lo}-{hi:g}"] = dict(n=len(b), classified=len(c), accuracy=float((c.best == c.truth).mean()) if len(c) else None)
    above = cl[cl.snr >= thr] if thr is not None else cl.iloc[:0]
    conf = float((((above.truth == "Ia") & (above.best == "II")) | ((above.truth == "II") & (above.best == "Ia"))).mean()) if len(above) else None
    per_type = {T: dict(n=int((R.injected == T).sum()),
                        accuracy_above_thr=float((above[above.injected == T].best == above[above.injected == T].truth).mean())
                        if len(above[above.injected == T]) else None) for T in INJ_TYPES}
    return dict(n_injections=len(R), n_classified=len(cl), snr_threshold=thr, ia_ii_confusion_above_thr=conf,
                accuracy_above_thr=float((above.best == above.truth).mean()) if len(above) else None,
                n_above_thr=len(above), per_snr_bin=bins, per_type=per_type,
                g_inj_pass=bool(thr is not None and conf is not None and conf <= 0.1))

def main():
    targets, xpdir, calib_path, contrast, outdir = sys.argv[1:6]
    budget = float(sys.argv[6]) if len(sys.argv) > 6 else 3 * 3600; nmax = int(sys.argv[7]) if len(sys.argv) > 7 else 600
    T0 = time.time(); os.makedirs(outdir, exist_ok=True); rng = np.random.default_rng(2121)
    from gaiaxpy.xp_epoch_spectra import load_calibration_libraries
    calib = load_calibration_libraries(calib_path)
    if X.check_kernel() > 5e-3: raise SystemExit("simulator is not linear enough for the kernel shortcut")
    TG = pd.read_csv(targets, dtype={"source_id": str})
    dm = pd.read_csv(contrast).dmag.dropna().values
    zt = TG[(TG.role == "target") & TG.z.notna()].z.astype(float).values
    zt = zt if len(zt) else np.array([0.1])
    hosts = []
    for r in TG.sample(frac=1, random_state=21).itertuples():           # targets and controls, shuffled
        if time.time() - T0 > budget * 0.4: break
        try: E = X.load_source(str(r.source_id), xpdir, calib)
        except Exception as ex: X.log("host", r.source_id, "unavailable", type(ex).__name__); continue
        Eq = [e for e in E if e["mjd"] < float(r.mjd_nondet) or e["mjd"] > float(r.mjd_peak) + 400]
        if len(Eq) < 12: continue
        nb = next(M.shape[1] for e in Eq for b, M in e["M"] if b == "bp"); nr = next(M.shape[1] for e in Eq for b, M in e["M"] if b == "rp")
        cb, cr = X.fit_host(Eq, nb, nr)
        if sample_sum(Eq[0], cb, cr) <= 0: continue
        z = float(r.z) if pd.notna(r.z) and float(r.z) > 0 else np.nan
        zs = bool(r.z_spec) if pd.notna(z) and pd.notna(getattr(r, "z_spec", np.nan)) else False
        hosts.append(dict(sid=str(r.source_id), role=r.role, Eq=Eq, cb=cb, cr=cr, z=z, z_spec=zs))
        X.log("host", r.source_id, r.role, len(Eq), "quiet transits")
    if not hosts: raise SystemExit("no host with >= 12 quiet transits could be loaded")
    rows, k, tries = [], 0, 0
    while k < nmax and time.time() - T0 < budget and tries < 20 * nmax:
        tries += 1
        h = hosts[tries % len(hosts)]; Ttype = INJ_TYPES[tries % len(INJ_TYPES)]
        if pd.notna(h["z"]): z_true, z_in, zspec = h["z"], h["z"], h["z_spec"]
        else: z_true, z_in, zspec = float(rng.choice(zt)), np.nan, False
        d = float(rng.choice(dm))
        got = inject_one(h["Eq"], h["cb"], h["cr"], Ttype, z_true, d, rng)
        if got is None: continue
        E, tnd, tpk, ndet = got
        row = pd.Series(dict(source_id=f"inj{k}", tns_name=f"inj{k}", role="inj", mjd_nondet=tnd, mjd_peak=tpk,
                             z=z_in, z_spec=zspec))
        row = next(pd.DataFrame([row]).itertuples())
        try: out = X.fit_epochs(E, row, None)
        except Exception as ex: X.log("fit error", type(ex).__name__, str(ex)[:120]); continue
        k += 1
        rec = dict(inj=k, host=h["sid"], host_role=h["role"], injected=Ttype, truth=FAM[Ttype], z=z_true,
                   z_given=z_in, dmag=d, n_det=ndet)
        o = pd.DataFrame([x for x in out if "type" in x])
        if len(o):
            o["fam"] = o.type.map(FAM); b = o.groupby("fam").chi2.min().sort_values()
            rec.update(best=b.index[0], dchi2=float(b.iloc[1] - b.iloc[0]) if len(b) > 1 else np.nan,
                       snr=float(o.snr.iloc[0]), best_type=o.sort_values("chi2").type.iloc[0])
        else: rec.update(best=None, dchi2=np.nan, snr=np.nan, note=out[0].get("note"))
        rows.append(rec)
        if k % 10 == 0:
            X.log(f"{k} injections, {time.time()-T0:.0f}s"); pd.DataFrame(rows).to_csv(os.path.join(outdir, "inject_xp.csv"), index=False)
    R = pd.DataFrame(rows); R.to_csv(os.path.join(outdir, "inject_xp.csv"), index=False)
    if not len(R): raise SystemExit("no injection completed")
    R["classified"] = R.dchi2 >= 25
    g = score(R); g.update(hosts=len(hosts), tries=tries, seconds=round(time.time() - T0))
    json.dump(g, open(os.path.join(outdir, "gate_inj.json"), "w"), indent=1, default=str)
    X.log("G-inj", {k: v for k, v in g.items() if k not in ("per_snr_bin", "per_type")})

if __name__ == "__main__":
    main()
