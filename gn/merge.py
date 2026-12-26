"""Step 3: combine shards. Public: totals, class mix and enrichment of rare classes among top scorers, gate verdict.
Sealed: the ranked list of top-scoring sources (source_id, model, label, score)."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import print_sealed, seal
import base64
NB = 2000
H = {}
for f in glob.glob("parts/**/hist_*.npz", recursive=True):
    z = np.load(f)
    for k in z.files:
        H[k] = H.get(k, 0) + z[k]
S = [json.load(open(f)) for f in glob.glob("parts/**/summary_*.json", recursive=True)]
tot = sum(s["rows"] for s in S)
models = sorted({k.split("|", 1)[0] for k in H}); labels = sorted({k.split("|", 1)[1] for k in H})
TOTAL = int(os.environ.get("TOTAL_ROWS", "101836005"))
res = {"complete": bool(S) and all(s.get("finished", True) for s in S) and sum(s["rows"] + s.get("dup_rows", 0) for s in S) == TOTAL,
       "parts": len(S), "parts_unfinished": sum(1 for s in S if not s.get("finished", True)), "expected_rows": TOTAL, "shards": len(S), "dup_rows": sum(s.get("dup_rows", 0) for s in S), "rows": tot, "invalid_vectors": sum(s["invalid_vectors"] for s in S), "models": {}}
gate = []
for m in models:
    per = {L: H.get(f"{m}|{L}", np.zeros(NB, np.int64)) for L in labels}
    allc = sum(per.values()); n = int(allc.sum())
    lab_tot = {L: int(v.sum()) for L, v in per.items() if L != "NONE"}
    nlab = sum(lab_tot.values())
    rare = [L for L, c in lab_tot.items() if nlab and c / nlab < 0.005]
    cum = np.cumsum(allc[::-1])[::-1]          # rows with score bin >= b
    out = {"rows": n, "labelled": nlab, "rare_classes": rare}
    for frac in (0.01, 0.001):
        b = int(np.searchsorted(-cum, -frac * n))   # first bin where cum <= frac*n
        b = min(max(b, 0), NB - 1)
        topL = {L: int(v[b:].sum()) for L, v in per.items()}
        ntop_lab = sum(c for L, c in topL.items() if L != "NONE")
        rare_top = sum(topL[L] for L in rare)
        base = sum(lab_tot[L] for L in rare) / nlab if nlab else float("nan")
        enr = (rare_top / ntop_lab) / base if ntop_lab and base else float("nan")
        # binomial 95% band under no enrichment
        p = base; nn = ntop_lab
        band = (p * nn + 1.645 * np.sqrt(nn * p * (1 - p))) / nn / p if nn and p else float("nan")
        out[f"top{frac}"] = {"n_top": int(sum(topL.values())), "labelled_top": ntop_lab, "rare_top": rare_top,
                             "rare_enrichment": enr, "null_95pct_enrichment": band,
                             "unlabelled_share": topL.get("NONE", 0) / max(1, sum(topL.values())),
                             "class_mix": dict(sorted(topL.items(), key=lambda x: -x[1])[:20])}
    g = out["top0.01"]
    out["PASS"] = bool(g["rare_enrichment"] >= 3 and g["null_95pct_enrichment"] < 1.5 and g["rare_top"] >= 100
                       and out["top0.001"]["rare_enrichment"] >= 3)
    gate.append(out["PASS"]); res["models"][m] = out
res["PASS"] = bool(gate and all(gate) and res["complete"])
print("RESULT", json.dumps(res, default=float, indent=1), flush=True)
json.dump(res, open("result.json", "w"), indent=1, default=float)
# sealed merged top list: decrypting needs the private key, so here we simply concatenate the sealed shard blobs
blobs = {os.path.basename(f): open(f).read() for f in glob.glob("parts/**/top_*.sealed", recursive=True)}
print("sealed shard lists:", len(blobs), flush=True)
for k in sorted(blobs):
    print("SHARD_FILE", k); print_sealed(blobs[k])
