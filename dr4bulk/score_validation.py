"""Known-object recovery: cross-match the validation-phase allstats tables (every southern source with >= 40 DR4 G epochs) with the
VSX periodic variables (VizieR B/vsx/vsx; amplitude >= 0.08 mag, max 11.5-19.5) and report how many are recovered at their VSX period.
  python score_validation.py ALLSTATS_DIR OUTDIR     (ALLSTATS_DIR/<file id>/allstats.csv.gz)
Recovered = passes the survey's light-curve cuts (prefilter, FAP < 1e-10, amplitude > 0.05, G 12-19, no scanning alias) AND the period
ratio to VSX is 1 (exact), 1/2 (half; usual for eclipsing binaries) or 2 (double) within 1.5 per cent."""
import os, sys, glob, json, subprocess
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
vsx_path = os.path.join(out, "vsx_south.csv")
if not os.path.exists(vsx_path): subprocess.run([sys.executable, os.path.join(HERE, "vsx_fetch.py"), vsx_path], check=True)
V = pd.read_csv(vsx_path)
A = pd.concat([pd.read_csv(f).assign(fid=os.path.basename(os.path.dirname(f))) for f in sorted(glob.glob(os.path.join(src, "*", "allstats.csv.gz")))], ignore_index=True)
print("validation files", A.fid.nunique(), "sources", len(A), "VSX", len(V))
def xyz(ra, de):
    ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
dist, j = cKDTree(xyz(V.RAJ2000.values, V.DEJ2000.values)).query(xyz(A.ra.values, A.dec.values), distance_upper_bound=2 * np.sin(np.radians(1.5 / 3600) / 2))
hit = np.isfinite(dist); M = A[hit].copy(); v = V.iloc[j[hit]].reset_index(drop=True)
M["vsx_name"] = v.Name.values; M["vsx_type"] = v.Type.values; M["vsx_period"] = v.Period.values; M["vsx_amp"] = (v["min"] - v["max"]).values
import re
GROUPS = [("EB (E, EA, EB, EW, ELL)", r"^(E|EA|EB|EW|ELL)([:(].*)?$"), ("RR Lyrae", r"^RR"), ("Cepheid", r"^(CEP|DCEP|CW|ACEP|T2CEP)"),
          ("delta Sct / SX Phe", r"^(DSCT|HADS|SXPHE|ROAM)"), ("rotational/spotted", r"^(ROT|BY|RS|FKCOM|SPOT|ACV)"),
          ("long-period (Mira, SR, L)", r"^(M|SR|SRA|SRB|SRC|SRD|L|LB|LC)$"), ("generic VAR", r"^VAR")]
def group(t):
    t = str(t).upper().strip().split("|")[0].split("/")[0]
    for g, rx in GROUPS:
        if re.match(rx, t): return g
    return "other"
M["group"] = M.vsx_type.map(group)
M["clean"] = (M.ruwe < 1.4) & ~(M.nb_g_5as < M.phot_g_mean_mag + 1)
M["gaia_dr3_name"] = M.vsx_name.str.startswith("Gaia DR3")
M["pass_prefilter"] = M.passed.astype(bool)
M["pass_cuts"] = (M.passed.astype(bool) & (M.fap < 1e-10) & (M.amp > 0.05) & (M.gmed >= 12) & (M.gmed <= 19) & (M.alias.fillna("") == ""))
q = M.period / M.vsx_period
M["match"] = np.where(~M.pass_cuts, "", np.where((q - 1).abs() < .015, "exact", np.where((q - .5).abs() < .008, "half", np.where((q - 2).abs() < .03, "double", "wrong"))))
M["recovered"] = M.match.isin(["exact", "half", "double"])
E = M[(M.gmed >= 12) & (M.gmed <= 19) & (M.n >= 40) & (M.vsx_period.between(0.02, 20)) & (M.vsx_amp >= 0.1)]   # in the survey's design range (periods 0.02-20 d)
def summ(g): return pd.Series(dict(n=len(g), prefilter=g.pass_prefilter.mean(), cuts=g.pass_cuts.mean(), recovered=g.recovered.mean(), exact=(g.match == "exact").mean(),
                                  half=(g.match == "half").mean(), double=(g.match == "double").mean(), wrong=(g.match == "wrong").mean()))
tab = [summ(E).rename("ALL (design range, VSX amp>=0.1)").to_frame().T]
tab += [E[E.clean].pipe(summ).rename("clean (RUWE<1.4, no close neighbour)").to_frame().T]
tab += [E[~E.gaia_dr3_name].pipe(summ).rename("VSX entries not from Gaia DR3").to_frame().T]
for g_, s in E.groupby("group"): tab.append(summ(s).rename("type: " + g_).to_frame().T)
for lo, hi in ((12, 14), (14, 16), (16, 17), (17, 18), (18, 19)): tab.append(summ(E[(E.gmed >= lo) & (E.gmed < hi)]).rename(f"G {lo}-{hi}").to_frame().T)
for lo, hi in ((.02, .2), (.2, 1), (1, 5), (5, 20)): tab.append(summ(E[(E.vsx_period >= lo) & (E.vsx_period < hi)]).rename(f"P {lo}-{hi} d").to_frame().T)
T = pd.concat(tab).round(3); T.to_csv(os.path.join(out, "validation_recovery.csv")); print(T.to_string())
M.drop(columns=["power"]).round(5).to_csv(os.path.join(out, "validation_matches.csv.gz"), index=False)
json.dump(dict(files=int(A.fid.nunique()), sources=len(A), vsx_matched=len(M), evaluated=len(E), recovered_fraction=float(E.recovered.mean()),
               recovered_any_exact=float((E.match == "exact").mean())), open(os.path.join(out, "validation_summary.json"), "w"), indent=1)
