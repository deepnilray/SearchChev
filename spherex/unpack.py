"""Owner side: decrypt search results and rank them. Run on a private machine only.

usage: python unpack.py KEY_FILE RESULTS_WORKTREE OUT_DIR
"""
import base64, csv, glob, json, os, sys
import pyrage

key, src, out = sys.argv[1:]
ids = [pyrage.x25519.Identity.from_str(l.strip()) for l in open(key)
       if l.startswith("AGE-SECRET-KEY-")]
os.makedirs(out, exist_ok=True)
rows, failed = [], []
for f in sorted(glob.glob(os.path.join(src, "search", "*", "*.age"))):
    d = json.loads(pyrage.decrypt(open(f, "rb").read(), ids))
    if f.endswith(".fail.age"):
        failed.append(d)
        continue
    open(os.path.join(out, f"{d['index']:04d}.npz"), "wb").write(base64.b64decode(d["npz"]))
    r = d["result"]
    rows.append(dict(index=d["index"], name=d["star"]["name"], **{
        k: r.get(k) for k in ("ok", "reason", "detected", "S", "B", "dB", "n_harm", "single",
                              "peak_ratio", "half_agree", "red", "companion", "T_dust",
                              "chi2_null", "sn", "blank_S", "halves")}))
rows.sort(key=lambda r: (not r["detected"], -(r["S"] or 0)))
with open(os.path.join(out, "ranked.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]))
    w.writeheader()
    w.writerows(rows)
json.dump(failed, open(os.path.join(out, "failed.json"), "w"), indent=1)
print(len(rows), "scored,", sum(bool(r["detected"]) for r in rows), "detected,", len(failed), "failed")
