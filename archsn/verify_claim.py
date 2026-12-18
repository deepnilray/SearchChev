"""Claim verification for channel 21 spectral classifications (PROOF_PLAN.md, protocol V2-V6), run before any TNS
classification report.  For each listed source, using exactly the xpfit.py model:
  V2 redshift profile : family verdict (Ia / II / Ibc / hot) and Delta chi^2 at every redshift of the grid
  V3 leave-one-out    : refit with each flare transit removed in turn
  V4 templates        : alternative templates (Ia: SALT3; II: V19 SN 2004et, 1999em; Ibc: V19 SN 2007gr, 1994I)
  V5 host model       : host fitted from pre-flare transits only, then post-flare only
  V6 null test        : same fit on a quiet window (real flare transits removed), must find nothing
A claim stands only if the claimed family wins with Delta chi^2 >= 25 in V3 (every case), V4 (every template set) and
V5 (both), over the whole redshift range allowed by the luminosity check in V2, and V6 finds no detection (Delta
chi^2 < 25 to the null, i.e. S/N < 5, and no family preference >= 25; a vacuous fit fails).
usage: python verify_claim.py CLAIMS.csv XPDIR CALIB.h5 OUT.json
CLAIMS.csv: source_id, tns_name, mjd_nondet, mjd_peak, claimed (Ia|II|Ibc|hot), z_lo, z_hi (luminosity-allowed range)
"""
import sys, json, copy, numpy as np, pandas as pd
from types import SimpleNamespace
sys.path.insert(0, "archsn"); import xpfit as X

FAM = {"IIP": "II", "IIL": "II", "IIn": "II"}
ALT = [("default", dict(X.TYPES)),
       ("alt-1", {**X.TYPES, "Ia": "salt3", "IIP": "v19-2004et", "IIL": "v19-2004et", "IIn": "nugent-sn2n", "Ibc": "v19-2007gr"}),
       ("alt-2", {**X.TYPES, "Ia": "salt2", "IIP": "v19-1999em", "IIL": "v19-1999em", "IIn": "nugent-sn2n", "Ibc": "v19-1994i"})]

def set_templates(m):
    X.TYPES.clear(); X.TYPES.update(m); X._src.clear(); X._tpk.clear()

def verdict(rows):
    R = pd.DataFrame([r for r in rows if r.get("type")])
    if R.empty: return dict(best=None, dchi2=0.0, snr=0.0, note=rows[0].get("note") if rows else "no fit")
    R["fam"] = R.type.map(lambda t: FAM.get(t, t))
    b = R.groupby("fam").chi2.min().sort_values()
    return dict(best=b.index[0], dchi2=float(b.iloc[1] - b.iloc[0]) if len(b) > 1 else 0.0,
                snr=float(R.snr.max()), z=float(R.loc[R.chi2.idxmin(), "z"]))

def run(E, row): return verdict(X.fit_epochs(E, row, None))

def main():
    C = pd.read_csv(sys.argv[1], dtype={"source_id": str}); cal = None
    from gaiaxpy.xp_epoch_spectra import load_calibration_libraries
    cal = load_calibration_libraries(sys.argv[3]); X.kernel()
    out = {}
    for c in C.itertuples():
      try:
        row = SimpleNamespace(source_id=c.source_id, tns_name=c.tns_name, role="target", mjd_nondet=c.mjd_nondet,
                              mjd_peak=c.mjd_peak, z=np.nan)
        E = X.load_source(c.source_id, sys.argv[2], cal)
        t0, tnd = c.mjd_peak, c.mjd_nondet
        flare = [i for i, e in enumerate(E) if tnd <= e["mjd"] <= t0 + 150]
        res = dict(claimed=c.claimed, n_transits=len(E), n_flare=len(flare))
        set_templates(ALT[0][1])
        res["V2_z"] = {f"{z:.2f}": run(E, SimpleNamespace(**{**row.__dict__, "z": z})) for z in X.Z_GRID}
        zs = [z for z in X.Z_GRID if c.z_lo <= z <= c.z_hi] or list(X.Z_GRID)
        def zrow(z): return SimpleNamespace(**{**row.__dict__, "z": z})
        def over_z(EE):
            vs = [run(EE, zrow(z)) for z in zs]; return dict(per_z=vs, ok=all(v["best"] == c.claimed and v["dchi2"] >= 25 for v in vs))
        res["V3_loo"] = [dict(drop=i, **over_z([e for j, e in enumerate(E) if j != i])) for i in flare]
        v4 = []
        for name, m in ALT[1:]:
            set_templates(m); v4.append(dict(templates=name, **over_z(E)))
        set_templates(ALT[0][1]); res["V4_templates"] = v4
        pre = [e for e in E if not (e["mjd"] > t0 + 400)]; post = [e for e in E if not (e["mjd"] < tnd)]
        res["V5_host"] = [dict(host="pre-only", **over_z(pre)), dict(host="post-only", **over_z(post))]
        quiet = [e for e in E if e["mjd"] < tnd or e["mjd"] > t0 + 400]   # no flare or tail light (fit_epochs' Q)
        ts = sorted(e["mjd"] for e in quiet); fake = None
        for cand in (t0 + 700, t0 - 500, t0 + 500, t0 - 700, *sorted({round(t + 10, 1) for t in ts}, key=lambda u: -sum(u - 15 <= t <= u + 80 for t in ts))):
            if sum(cand - 15 <= t <= cand + 80 for t in ts) >= 3 and sum((t < cand - 60) or (t > cand + 400) for t in ts) >= 4:
                fake = cand; break
        if fake is None: res["V6_null"] = dict(note="no quiet window with enough transits")
        else:
            nrow = SimpleNamespace(**{**row.__dict__, "mjd_peak": fake, "mjd_nondet": fake - 60})
            vs = [run(quiet, SimpleNamespace(**{**nrow.__dict__, "z": z})) for z in zs]
            res["V6_null"] = dict(window_peak=fake, per_z=vs, ok=all(v["best"] is not None and v["snr"] < 5 and v["dchi2"] < 25 for v in vs))
        inr = [v for k, v in res["V2_z"].items() if c.z_lo <= float(k) <= c.z_hi]
        ok = [bool(flare) and all(x["ok"] for x in res["V3_loo"]), all(x["ok"] for x in res["V4_templates"]),
              all(x["ok"] for x in res["V5_host"]), res["V6_null"].get("ok", False),
              bool(inr) and all(v["best"] == c.claimed and v["dchi2"] >= 25 for v in inr)]
        res["passes"] = dict(V3=ok[0], V4=ok[1], V5=ok[2], V6=ok[3], V2_in_range=ok[4]); res["claim_stands"] = all(ok)
        out[c.tns_name] = res
      except Exception as ex:
        out[c.tns_name] = dict(claimed=c.claimed, claim_stands=False, error=f"{type(ex).__name__}: {str(ex)[:300]}")
      print(c.tns_name, "(sealed)", flush=True)
      json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)

if __name__ == "__main__":
    main()
