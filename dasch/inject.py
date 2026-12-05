"""Injection-recovery: inject synthetic long-term fades/brightenings and single dimming/brightening episodes of a
grid of amplitudes into REAL cleaned DASCH light curves and re-score them with the frozen pipeline
(plate offsets, noise floors and comparison-star calibration all taken from the un-injected field).
Usage: python inject.py OUT.json clean_lcs.pkl.gz [more.pkl.gz ...]"""
import sys, os, json, gzip, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis as an

TREND_AMPS = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2]        # total change 1890 -> 1990 (mag)
EP_AMPS = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0]                # episode depth (mag)
EP_LEN = 6                                              # consecutive plates
N_PER = 200


def inject_trend(st, A):
    s = dict(st); s["m"] = st["m"] + A * (st["t"] - 1890.0) / 100.0
    return s


def inject_episode(st, A, rng, length=EP_LEN):
    n = len(st["t"])
    for _ in range(50):
        i = int(rng.integers(5, n - length - 5))
        if len(set(st["series"][i:i + length])) >= 2: break
    else:
        return None
    s = dict(st); m = st["m"].copy(); m[i:i + length] += A; s["m"] = m
    return s


def recovery(stars, ctx, seed=7):
    rng = np.random.default_rng(seed)
    res = {"trend": {}, "episode": {}}
    pool = [s for s in stars if len(s["t"]) >= an.MIN_CLEAN]
    def sample():
        idx = rng.choice(len(pool), size=min(N_PER, len(pool)), replace=False)
        return [pool[i] for i in idx]
    for sign, nm in [(+1, "fade"), (-1, "brighten")]:
        for A in TREND_AMPS:
            hit = anyc = 0; tot = 0; hit_b = tot_b = 0; hit_f = tot_f = 0
            for st in sample():
                m = an.score_star(inject_trend(st, sign * A), ctx); tot += 1
                ok = any(c.startswith("TREND") for c in m["classes"]); hit += ok; anyc += bool(m["classes"])
                if st["g"] < 12.5: hit_b += ok; tot_b += 1
                else: hit_f += ok; tot_f += 1
            res["trend"][f"{nm}_{A}"] = dict(n=tot, recovered=hit / tot, any_class=anyc / tot,
                                            bright=hit_b / max(tot_b, 1), faint=hit_f / max(tot_f, 1))
    for sign, nm in [(+1, "dim"), (-1, "brighten")]:
        for A in EP_AMPS:
            hit = anyc = tot = 0
            for st in sample():
                s2 = inject_episode(st, sign * A, rng)
                if s2 is None: continue
                m = an.score_star(s2, ctx); tot += 1
                hit += any(c.startswith("EPISODE") for c in m["classes"]); anyc += bool(m["classes"])
            res["episode"][f"{nm}_{A}"] = dict(n=tot, recovered=hit / max(tot, 1), any_class=anyc / max(tot, 1))
    # baseline false-alarm rate (no injection)
    fa = [bool(an.score_star(s, ctx)["classes"]) for s in sample()]
    res["baseline_false_alarm_rate"] = float(np.mean(fa))
    return res


if __name__ == "__main__":
    out = sys.argv[1]; stars = []
    for p in sys.argv[2:]:
        stars += pickle.load(gzip.open(p))
    st2, metrics, table, ctx = an.analyse_field(stars)
    res = recovery(st2, ctx); res["n_stars"] = len(st2)
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))
