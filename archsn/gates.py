"""Score the channel 21 pilot against its pre-set gates from the public done.json files.
  python gates.py RESULTS_CHECKOUT OUTDIR
Gates (fixed before the pilot, see FROZEN.md):
  G1 injection recovery >= 50% for injected peak contrast >= 0.75 mag with >= 3 epochs between 15 d before and 60 d after peak
  G2 recovery of Gaia-alerted supernovae (published class contains SN) >= 50%, among those with >= 6 epochs at |b| >= 15
  G3 detections in shuffled-time light curves <= 0.2% of the shuffled sample
Reported, not gated: detection rate among Gaia-classified stars, detections per million eligible light curves, and the
recovery curve against peak contrast."""
import os, sys, json, glob
import numpy as np, pandas as pd

def main(res, out):
    os.makedirs(out, exist_ok=True)
    S = [json.load(open(p)) for p in glob.glob(os.path.join(res, "pilot", "*", "done.json"))]
    inj = [pd.DataFrame(s["inj"]) for s in S if "inj" in s]
    I = pd.concat(inj, ignore_index=True) if inj else pd.DataFrame(columns=["dpk", "covered", "rec", "host_gal"])
    tot = lambda k: int(sum(s.get(k, 0) for s in S))
    g1s = I[(I.dpk >= 0.75) & (I.covered >= 3)]
    g1 = float(g1s.rec.mean()) if len(g1s) else float("nan")
    sn_seen, sn_rec = tot("sn_alerts_seen"), tot("sn_alerts_recovered")
    g2 = sn_rec / sn_seen if sn_seen else float("nan")
    shn, shd = tot("shuffled_n"), tot("shuffled_det")
    g3 = shd / shn if shn else float("nan")
    curve = []
    for lo, hi in [(0.1, 0.3), (0.3, 0.5), (0.5, 0.75), (0.75, 1.0), (1.0, 1.5), (1.5, 2.5)]:
        x = I[(I.dpk >= lo) & (I.dpk < hi) & (I.covered >= 3)]
        curve.append(dict(dpk=f"{lo}-{hi}", n=int(len(x)), recovered=round(float(x.rec.mean()), 3) if len(x) else None))
    r = dict(files=len(S), eligible=tot("n_eligible"), long=tot("n_long"), detections=tot("n_det"),
             flare=tot("n_flare"), orphan=tot("n_orphan"), detections_already_alerted=tot("n_det_alerted"),
             star_eligible=tot("n_star_eligible"), star_detections=tot("n_star_det"),
             G1_injection=dict(value=round(g1, 4), n=int(len(g1s)), threshold=0.50, passed=bool(g1 >= 0.50)),
             G2_alerted_SN=dict(value=round(g2, 4) if sn_seen else None, recovered=sn_rec, seen=sn_seen, threshold=0.50,
                                passed=bool(sn_seen >= 20 and g2 >= 0.50)),
             G3_shuffled=dict(value=round(g3, 5), n=shn, detections=shd, threshold=0.002, passed=bool(shn > 0 and g3 <= 0.002)),
             recovery_curve=curve)
    r["ALL_PASSED"] = r["G1_injection"]["passed"] and r["G2_alerted_SN"]["passed"] and r["G3_shuffled"]["passed"]
    json.dump(r, open(os.path.join(out, "gates.json"), "w"), indent=1)
    print(json.dumps(r, indent=1))

if __name__ == "__main__": main(sys.argv[1], sys.argv[2])
