"""fold_sheet.py - phase-folded ZTF light curve of every candidate (strongest detecting light curve, both of its bands
from the same field/quadrant if present), folded at the vetted period; 20 phase bins overplotted. Title colour: green PASS.
usage: python fold_sheet.py candidates_vetted.csv lc_checks.csv out.png lcs.pkl [...]"""
import sys, pickle
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = pd.read_csv(sys.argv[1]); L = pd.read_csv(sys.argv[2]); store = {}
for p in sys.argv[4:]:
    store.update(pickle.load(open(p, "rb")))
n = len(D); cols = 6; rows = int(np.ceil(n / cols))
fig, ax = plt.subplots(rows, cols, figsize=(cols * 3, rows * 2.4))
for a in ax.flat: a.axis("off")
for i, d in enumerate(D.itertuples()):
    a = ax.flat[i]; a.axis("on")
    l = L[L.source_id == d.source_id].sort_values("logfap").iloc[0]
    P = d.period_best_min / 1440
    for band, col in (("g", "tab:green"), ("r", "tab:red"), ("i", "tab:purple")):
        for lc in store[d.source_id]:
            if lc["field"] == l.field and lc["rcid"] == l.rcid and lc["band"] == band:
                ph = (lc["t"] / P) % 1; m = lc["m"] - np.median(lc["m"])
                a.plot(np.r_[ph, ph + 1], np.r_[m, m], ".", ms=1.2, color=col, alpha=0.35)
                b = np.floor(ph * 20).astype(int); mb = [np.median(m[b == k]) if (b == k).sum() > 2 else np.nan for k in range(20)]
                x = (np.arange(20) + 0.5) / 20
                a.plot(np.r_[x, x + 1], np.r_[mb, mb], "-", color=col, lw=1.2)
    lim = np.nanpercentile(np.abs(np.concatenate([lc["m"] - np.median(lc["m"]) for lc in store[d.source_id]
                                                  if lc["field"] == l.field and lc["rcid"] == l.rcid])), 97)
    a.set_ylim(lim * 1.3, -lim * 1.3); a.set_xlim(0, 2)
    a.set_title(f"{i+1} {d.source_id}\nP={d.period_best_min:.2f} min G={d.G:.1f} f{l.field}/{l.rcid}", fontsize=7,
                color="green" if d.verdict == "PASS" else "black")
    a.tick_params(labelsize=6)
plt.tight_layout(); plt.savefig(sys.argv[3], dpi=100)
