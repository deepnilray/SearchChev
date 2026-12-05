"""Write order.txt: nside=64 pixels, cells of coverage_nside4.csv by decreasing usable-exposure count (densest plate coverage first);
cells not yet planned come last (in index order). Usage: python make_order.py [out]"""
import csv, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
cov = {}
here = os.path.dirname(os.path.abspath(__file__))
for r in csv.DictReader(open(os.path.join(here, "coverage_nside4.csv"))): cov[int(r["cell"])] = int(r["n_usable"])
cells = sorted(range(192), key=lambda c: (-cov.get(c, -1), c))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "order.txt")
with open(out, "w") as f:
    for c in cells:
        for p in range(c * 256, (c + 1) * 256): f.write(f"{p}\n")      # nested nside=4 cell c contains nside=64 pixels c*256..c*256+255
print(len(cells), "cells,", sum(1 for c in cells if c in cov), "planned")
