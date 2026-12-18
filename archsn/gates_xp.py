"""Score gate G-ctrl of PROOF_PLAN.md on the control supernovae fitted by xpfit.py.
A control is classified when its best type beats every other type by Delta chi^2 >= 25 (II family = IIP, IIL, IIn
pooled, i.e. the best of them).  Pass: >= 80% correct among classified controls in every alert-magnitude bin
(16.5-17.5, 17.5-18.5, 18.5-19.5) that has >= 5 classified controls, overall Ia<->II confusion <= 10%, and >= 10
classified controls.  per_bin lists each bin, so the bins used for target claims can be checked against it.
Also reports the detection S/N of each control (G-inj, which sets the claim threshold in PROOF_PLAN.md, is separate).
usage: python gates_xp.py fits_controls.csv TARGETS.csv OUT.json"""
import sys, json, numpy as np, pandas as pd

F = pd.read_csv(sys.argv[1], dtype={"source_id": str}); T = pd.read_csv(sys.argv[2], dtype={"source_id": str})
F = F.reindex(columns=list(F.columns) + [c for c in ("type", "role", "chi2", "snr") if c not in F.columns])
F = F[F.type.notna() & F.role.astype(str).str.startswith("control")]
F = F.copy(); F["fam"] = F.type.replace({"IIP": "II", "IIL": "II", "IIn": "II"})
mag = T.set_index("source_id")["mag"] if "mag" in T else pd.Series(dtype=float)
rows = []
for sid, g in F.groupby("source_id"):
    b = g.groupby("fam").chi2.min().sort_values()
    truth = g.role.iloc[0].replace("control_", "")
    d = float(b.iloc[1] - b.iloc[0]) if len(b) > 1 else np.nan
    rows.append(dict(source_id=str(sid), truth=truth, best=b.index[0], dchi2=d, snr=float(g.snr.max()),
                     mag=float(mag.get(str(sid), np.nan)), classified=bool(d >= 25)))
R = pd.DataFrame(rows, columns=["source_id", "truth", "best", "dchi2", "snr", "mag", "classified"])
R["classified"] = R.classified.astype(bool)
cl = R.loc[R.classified]
acc = float((cl.best == cl.truth).mean()) if len(cl) else np.nan
conf = float((((cl.truth == "Ia") & (cl.best == "II")) | ((cl.truth == "II") & (cl.best == "Ia"))).mean()) if len(cl) else np.nan
per_bin = {}
for lo in (16.5, 17.5, 18.5):
    c = cl[(cl.mag >= lo) & (cl.mag < lo + 1)]
    per_bin[f"{lo}-{lo+1}"] = dict(n_classified=len(c), accuracy=float((c.best == c.truth).mean()) if len(c) else None)
bins_ok = all(v["accuracy"] >= 0.8 for v in per_bin.values() if v["n_classified"] >= 5)
# indicative S/N threshold from controls: the lowest S/N above which >= 90% of >= 5 classified controls are correct
srt = R.sort_values("snr", ascending=False); thr = None
for s in srt.snr:
    sub = srt[(srt.snr >= s) & srt.classified]
    if len(sub) >= 5 and (sub.best == sub.truth).mean() >= 0.9: thr = float(s)
out = dict(n_controls=len(R), n_classified=len(cl), accuracy=acc, ia_ii_confusion=conf, per_bin=per_bin,
           snr_threshold_controls=thr,
           g_ctrl_pass=bool(len(cl) >= 10 and acc >= 0.8 and conf <= 0.1 and bins_ok), controls=R.to_dict("records"))
json.dump(out, open(sys.argv[3], "w"), indent=1, default=str)
print({k: v for k, v in out.items() if k != "controls"})
