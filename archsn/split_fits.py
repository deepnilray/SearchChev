"""Split xpfit output: controls stay public, every target file is sealed (age) until the gates pass.
A row or file is public only if its source is a control and not a target; anything else is sealed.
usage: python split_fits.py FITDIR TARGETS.csv"""
import sys, os, glob, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import seal
d, t = sys.argv[1], pd.read_csv(sys.argv[2], dtype={"source_id": str})
F = pd.read_csv(os.path.join(d, "fits.csv"), dtype={"source_id": str})
ctrl = set(t[t.role.astype(str).str.startswith("control")].source_id) - set(t[t.role == "target"].source_id)
pub = F.source_id.isin(ctrl)
F[pub].to_csv(os.path.join(d, "fits_controls.csv"), index=False)
F[~pub].to_csv(os.path.join(d, "fits_targets.csv"), index=False)
seal.seal_files([os.path.join(d, "fits_targets.csv")] + [p for p in glob.glob(os.path.join(d, "*"))
                if not p.endswith((".age", ".csv", ".json")) and os.path.basename(p).split(".")[0] not in ctrl])
os.remove(os.path.join(d, "fits.csv"))
left = [p for p in glob.glob(os.path.join(d, "*")) if not p.endswith(".age")
        and os.path.basename(p) not in ("fits_controls.csv",) and os.path.basename(p).split(".")[0] not in ctrl]
if left: raise SystemExit(f"unsealed non-control files remain: {left}")
