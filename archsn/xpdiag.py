"""Diagnostics for xpfit.py on control supernovae only (public Gaia alerts): how many epoch spectra the archive
returns, how many get instrument matrices, how many survive sample cuts, and the transit-time range.
usage: python xpdiag.py fit_targets.csv CALIB.h5 N"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "archsn"); import xpfit as X
from gaiaxpy.xp_epoch_spectra import load_epoch_spectra, evaluate_aij, evaluate_design, load_calibration_libraries
T = pd.read_csv(sys.argv[1], dtype={"source_id": str}); T = T[T.role.str.startswith("control")].head(int(sys.argv[3]))
cal = load_calibration_libraries(sys.argv[2])
for r in T.itertuples():
    sid = int(r.source_id)
    try:
        by = load_epoch_spectra(sid, disable_info=True); sp = list(by.get(sid, []))
        nbp = sum(s.xp.name == "BP" for s in sp); nrp = len(sp) - nbp
        tids = sorted({s.transit_id for s in sp}); mj = np.array([X.transit_mjd(t) for t in tids])
        tab = evaluate_aij({sid: sp}, cal, full=True, disable_info=True)
        nb_aij = tab.bp_a_ij.notna().sum(); nr_aij = tab.rp_a_ij.notna().sum()
        tab2 = evaluate_aij({sid: sp}, cal, full=True, disable_info=True, recover_non_nominal=True)
        E = X.load_source(r.source_id, "/nonexistent", cal)
        print(f"{r.tns_name}: spectra BP={nbp} RP={nrp} transits={len(tids)} mjd {mj.min():.0f}-{mj.max():.0f} "
              f"| aij BP={nb_aij} RP={nr_aij} (with non-nominal BP={tab2.bp_a_ij.notna().sum()} RP={tab2.rp_a_ij.notna().sum()}) "
              f"| usable transits={len(E)} | samples/spectrum median={np.median([len(s.flux) for s in sp]):.0f} "
              f"outlier frac={np.mean([np.mean(s.outlier_mask) for s in sp]):.2f} | window nondet={r.mjd_nondet:.0f} peak={r.mjd_peak:.0f}", flush=True)
        if r.Index == T.index[0]:
            s0 = sp[0]; print("  fields:", {k: (type(v).__name__) for k, v in s0.__dict__.items()})
            print("  first transit ids / mjd:", list(zip(tids[:5], mj[:5].round(2))))
    except Exception as e:
        print(r.tns_name, "ERROR", type(e).__name__, str(e)[:200], flush=True)
