"""Synthetic shard files in the format of fetch.py (for end-to-end tests of model.py and calib05.py, no network).
Usage: python synth_shards.py OUTDIR [NFIELDS] [STARS_PER_FIELD]"""
import os, sys, gzip, pickle
import numpy as np

SERIES = ["ac", "mc", "a", "rh", "dnb", "ka"]


def make(out, nfields=60, nper=40, seed=0):
    rng = np.random.default_rng(seed)
    stars, fields = {}, []
    sid = 10 ** 15 + seed * 10 ** 7
    for f in range(nfields):
        nplate = 500
        tp = np.sort(np.concatenate([rng.uniform(1889, 1953, int(nplate * 0.7)), rng.uniform(1969.5, 1990, int(nplate * 0.3))]))
        ser = np.where(tp < 1953, rng.choice(SERIES[:3], nplate)[:len(tp)], rng.choice(SERIES[3:], nplate)[:len(tp)])
        zp = rng.normal(0, 0.15, len(tp)) + np.where(tp > 1960, 0.08, 0.0)           # plate zero points + gap offset
        lim = rng.uniform(14.5, 16.5, len(tp)).astype(np.float32)
        members = []
        for j in range(nper):
            sid += 1; G = rng.uniform(9, 13.5); c = rng.uniform(0.5, 1.1); B = G + 0.6 + 0.5 * c
            keep = rng.random(len(tp)) < 0.8
            t = tp[keep]; m = (B + zp[keep] + 0.05 * (B - 12) * (tp[keep] > 1960) + rng.normal(0, 0.12, keep.sum())).astype(np.float32)
            plate = np.array([f"p{f}_{k}" for k in np.where(keep)[0]])
            stars[sid] = dict(t=t, m=m, e=np.full(len(t), 0.12, np.float32), series=ser[keep].astype("U8"), plate=plate,
                              cdist=rng.uniform(0, 5, len(t)).astype(np.float32), lim=lim[keep], frozen=np.ones(len(t), bool),
                              aflag0=np.ones(len(t), bool),
                              meta=dict(source_id=sid, G=float(G), bp_rp=float(c), apass_b=float(B + rng.normal(0, 0.03))))
            members.append(sid)
        fields.append(dict(name=f"T{seed}_{f}", sample="synthetic", target=members[0], members=members, twins=[], radius_deg=0.5))
    with gzip.open(out, "wb") as fh:
        pickle.dump(dict(stars=stars, fields=fields, fails={}, stats={"ok": len(stars)}, done=True, n_targets=nfields,
                         api_calls=0, api_retries=0), fh, protocol=5)


if __name__ == "__main__":
    d = sys.argv[1]; os.makedirs(d, exist_ok=True)
    nf = int(sys.argv[2]) if len(sys.argv) > 2 else 60; npf = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    for k in range(2):
        make(os.path.join(d, f"shard{k}.pkl.gz"), nf, npf, seed=k)
