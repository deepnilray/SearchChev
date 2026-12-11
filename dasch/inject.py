"""Injection-recovery: inject synthetic long-term fades/brightenings and single dimming/brightening episodes of a
grid of amplitudes into REAL cleaned DASCH light curves and re-score them with the pipeline (plate offsets, noise
floors and comparison-star calibration all taken from the un-injected field).

Each pixel is analysed as its own field, exactly as in the survey (v1 pooled all test pixels into one field).
Trends are injected about the star's median epoch, m + A (t - t_med) / 100, so A is the change per century and the
star's median magnitude (which picks its plate-offset group and calibration bin) is unchanged.

Every trend rule in analysis.TREND_METHODS plus the v1 "binned" rule is scored on the same injected light curves, with
  recovery per amplitude (bright G < 12.5 / faint), the share of injected stars failing each trend condition, and
  false alarms on the un-injected stars: TREND-class rate and any-class rate (all stars, and excluding VSX-known stars).
Pixels named in --holdout are reported separately (held out from the choice of rule).
Usage: python inject.py OUT.json [--holdout PIX,PIX] clean_lcs.pkl.gz [more.pkl.gz ...]   (file name = <pixel>.pkl.gz)"""
import sys, os, json, gzip, pickle, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis as an

TREND_AMPS = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2]        # change per century (mag)
EP_AMPS = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0]                # episode depth (mag)
EP_LEN = 6                                              # consecutive plates
N_PER_PIX = 150                                         # injected stars per amplitude per pixel (fewer if the pixel is small)
METHODS = ["binned"] + list(an.TREND_METHODS)


def inject_trend(st, A):
    s = dict(st); s["m"] = st["m"] + A * (st["t"] - np.median(st["t"])) / 100.0
    return s


def inject_episode(st, A, rng, length=EP_LEN):
    n = len(st["t"])
    if n < length + 11: return None
    for _ in range(50):
        i = int(rng.integers(5, n - length - 5))
        if len(set(st["series"][i:i + length])) >= 2: break
    else:
        return None
    s = dict(st); m = st["m"].copy(); m[i:i + length] += A; s["m"] = m
    return s


def is_trend(cls):
    return any(c.startswith("TREND") for c in cls)


def new_acc():
    return {"trend": {}, "episode": {}, "fa": {}}


def add(d, key, **kv):
    e = d.setdefault(key, {})
    for k, v in kv.items(): e[k] = e.get(k, 0) + v


def recovery_pixel(stars, metrics, ctx, acc, seed):
    rng = np.random.default_rng(seed)
    pool = [s for s in stars if len(s["t"]) >= an.MIN_CLEAN]
    def sample():
        idx = rng.choice(len(pool), size=min(N_PER_PIX, len(pool)), replace=False)
        return [pool[i] for i in idx]
    for sign, nm in [(+1, "fade"), (-1, "brighten")]:
        for A in TREND_AMPS:
            key = f"{nm}_{A}"
            for st in sample():
                m = an.score_star(inject_trend(st, sign * A), ctx)
                bright = st["g"] < 12.5
                for meth in METHODS:
                    cls = an.classify(m, meth); ok = is_trend(cls)
                    chk = an.trend_checks(m, meth) if m["n_clean"] >= an.MIN_CLEAN and m["n_series10"] >= 2 else {}
                    add(acc["trend"].setdefault(meth, {}), key, n=1, hit=int(ok), n_b=int(bright), hit_b=int(ok and bright),
                        n_f=int(not bright), hit_f=int(ok and not bright), any_class=int(bool(cls)),
                        fail_basic=int(not chk), **{"fail_" + c: int(not v) for c, v in chk.items()})
    for sign, nm in [(+1, "dim"), (-1, "brighten")]:
        for A in EP_AMPS:
            for st in sample():
                s2 = inject_episode(st, sign * A, rng)
                if s2 is None: continue
                m = an.score_star(s2, ctx)
                add(acc["episode"], f"{nm}_{A}", n=1, hit=int(any(c.startswith("EPISODE") for c in m["classes"])), any_class=int(bool(m["classes"])))
    for meth in METHODS:   # false alarms on every un-injected star of the pixel
        for m in metrics:
            cls = an.classify(m, meth)
            known = bool(m.get("known_vsx"))
            add(acc["fa"], meth, n=1, trend=int(is_trend(cls)), any=int(bool(cls)), n_unknown=int(not known),
                trend_unknown=int(is_trend(cls) and not known), any_unknown=int(bool(cls) and not known))


def summarise(acc):
    out = {"trend": {}, "episode": {}, "false_alarm": {}}
    for meth, d in acc["trend"].items():
        out["trend"][meth] = {k: dict(n=v["n"], recovered=round(v["hit"] / v["n"], 4), bright=round(v["hit_b"] / max(v["n_b"], 1), 4),
                                      faint=round(v["hit_f"] / max(v["n_f"], 1), 4), any_class=round(v["any_class"] / v["n"], 4),
                                      fail={c[5:]: round(v[c] / v["n"], 4) for c in v if c.startswith("fail_")})
                              for k, v in d.items()}
    for k, v in acc["episode"].items():
        out["episode"][k] = dict(n=v["n"], recovered=round(v["hit"] / max(v["n"], 1), 4), any_class=round(v["any_class"] / max(v["n"], 1), 4))
    for meth, v in acc["fa"].items():
        out["false_alarm"][meth] = dict(n=v["n"], trend_rate=round(v["trend"] / v["n"], 5), any_rate=round(v["any"] / v["n"], 5),
                                        n_trend=v["trend"], n_any=v["any"], n_not_known=v["n_unknown"],
                                        trend_rate_not_known=round(v["trend_unknown"] / max(v["n_unknown"], 1), 5),
                                        any_rate_not_known=round(v["any_unknown"] / max(v["n_unknown"], 1), 5))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("pkl", nargs="+"); ap.add_argument("--holdout", default="")
    a = ap.parse_args()
    hold = {int(x) for x in a.holdout.split(",") if x.strip()}
    groups = {"dev": new_acc(), "holdout": new_acc()}; npix = {"dev": [], "holdout": []}; nstar = {"dev": 0, "holdout": 0}
    for p in sorted(a.pkl):
        pix = int(os.path.basename(p).split(".")[0])
        stars = pickle.load(gzip.open(p))
        st2, metrics, _, ctx = an.analyse_field(stars)
        if ctx is None: print("pixel", pix, "too few stars, skipped", flush=True); continue
        for s, m in zip(st2, metrics): m["known_vsx"] = bool(s.get("vsx"))
        g = "holdout" if pix in hold else "dev"
        recovery_pixel(st2, metrics, ctx, groups[g], seed=pix)
        npix[g].append(pix); nstar[g] += len(st2)
        print("pixel", pix, g, len(st2), "stars", flush=True)
    res = {"note": __doc__.split("Usage")[0].strip(), "trend_methods": {"binned": "v1 rule", **an.TREND_METHODS},
           "constants": dict(Z_CAND=an.Z_CAND, TREND_MIN_CHANGE=an.TREND_MIN_CHANGE, TREND_MIN_RATE=an.TREND_MIN_RATE,
                             TREND_T_MIN=an.TREND_T_MIN, JK_T_MIN=an.JK_T_MIN, TREND_CLUSTER_YR=an.TREND_CLUSTER_YR, HUBER_C=an.HUBER_C)}
    for g in groups:
        if npix[g]: res[g] = dict(pixels=npix[g], n_stars=nstar[g], **summarise(groups[g]))
    json.dump(res, open(a.out, "w"), indent=1)
    for g in ("dev", "holdout"):
        if g not in res: continue
        print(f"== {g}: pixels {npix[g]}, {nstar[g]} stars")
        for meth in METHODS:
            tr = res[g]["trend"][meth]; fa = res[g]["false_alarm"][meth]
            print(f"{meth:18s} FA trend {fa['trend_rate']:.4f} any {fa['any_rate']:.4f} | " +
                  " ".join(f"{k}:{tr[k]['recovered']:.2f}" for k in tr), flush=True)


if __name__ == "__main__":
    main()
