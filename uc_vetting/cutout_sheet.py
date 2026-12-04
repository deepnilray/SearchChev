"""cutout_sheet.py - DSS2 and Pan-STARRS1 colour cutouts (40" square, CDS hips2fits) for each candidate, 8" circle drawn.
usage: python cutout_sheet.py cands.csv out.jpg"""
import sys, io, time
import numpy as np, pandas as pd, requests, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
URL = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"
HIPS = {"DSS2": "CDS/P/DSS2/color", "PS1": "CDS/P/PanSTARRS/DR1/color-z-zg-g"}
FOV = 40 / 3600

def img(h, ra, dec):
    for k in range(3):
        try:
            r = requests.get(URL, params=dict(hips=h, width=160, height=160, fov=FOV, ra=ra, dec=dec, format="jpg"), timeout=60)
            if r.ok:
                return plt.imread(io.BytesIO(r.content), format="jpg")
        except Exception:
            time.sleep(3)
    return None

C = pd.read_csv(sys.argv[1]); n = len(C); cols = 8; rows = int(np.ceil(2 * n / cols))
fig, ax = plt.subplots(rows, cols, figsize=(cols * 2, rows * 2.15))
for a in ax.flat: a.axis("off")
for i, c in enumerate(C.itertuples()):
    for j, (lab, h) in enumerate(HIPS.items()):
        a = ax.flat[2 * i + j]; im = img(h, c.ra, c.dec)
        if im is not None:
            a.imshow(im, origin="upper")
            a.add_patch(Circle((80, 80), 8 / 40 * 160, fill=False, ec="cyan", lw=0.7))
        a.set_title(f"{i+1} {lab} G={c.G:.1f}", fontsize=7)
plt.tight_layout(); plt.savefig(sys.argv[2], dpi=110)
