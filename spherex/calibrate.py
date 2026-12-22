"""Set thresholds on TRAIN controls, then report once on holdout, positives,
injections and shuffled spectra.

usage: python calibrate.py RESULTS_WORKTREE
Writes templates.npz, frozen.json, report.json into the worktree. Exits 0 also when
the rule fails (frozen.json then says passed: false and search cannot start).
"""
import glob, hashlib, json, os, random, sys
from multiprocessing import Pool
import numpy as np

import detect, templates
from extract import read_list, load_rows

SEED = 20261222
LISTS = ("templates", "ctrl_wdm", "ctrl_wd", "pos")
AMPS = (0.1, 0.3, 1.0)
NINJ = 30
MAX_FP_FRAC, MIN_RECOVERY, MIN_EXTRACTED = 0.02, 0.40, 0.75
HERE = os.path.dirname(os.path.abspath(__file__))
LIB = None


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load_all(out):
    data = {}
    for name in LISTS:
        stars = []
        for i, t in enumerate(read_list(name)):
            f = glob.glob(os.path.join(out, "data", "*", f"{name}_{i:04d}.npz"))
            stars.append((t, load_rows(f[0]) if f else None))
        data[name] = stars
    return data


def split(stars):
    """Fixed-seed 50/50 split of one control list into (train, holdout)."""
    idx = list(range(len(stars)))
    random.Random(SEED).shuffle(idx)
    half = len(idx) // 2
    return [stars[i] for i in idx[:half]], [stars[i] for i in idx[half:]]


def init(path):
    global LIB
    LIB = detect.Library.load(path)


def score(job):
    rows, extras = job
    try:
        return detect.analyse_star(rows, LIB, extras)
    except Exception as e:
        return dict(ok=False, reason=f"{type(e).__name__}: {str(e)[:200]}")


def inject(rows, B, amp, width=0.08, start=0):
    """Add a cyclotron-like run of three consecutive harmonics of B (weights 0.6, 1,
    0.6), amplitude as a fraction of the local continuum. start picks the run."""
    out = rows.copy()
    l, y, _, _ = detect.spectrum(rows, 35)
    m = out[:, 0] == 0
    lam = out[m, 1]
    cont = np.interp(np.log(lam), np.log(l), np.clip(y, 0, None))
    runs = detect.windows(lam, B, width)
    if runs:
        _, centres = runs[start % len(runs)]
        for c, wt in zip(centres, (0.6, 1.0, 0.6)):
            out[m, 3] += amp * wt * cont * np.exp(-.5 * (np.log(lam / c) / width) ** 2)
    return out


def shuffle(rows, seed):
    """Planted failure: permute the wavelength labels of the target exposures."""
    out = rows.copy()
    m = np.flatnonzero(out[:, 0] == 0)
    p = np.random.default_rng(seed).permutation(m)
    out[m, 1:3] = out[p, 1:3]
    return out


def main(out):
    frozen_path = os.path.join(out, "frozen.json")
    if os.path.exists(os.path.join(out, "report.json")):
        print("report.json already exists: the holdout is reported once only")
        return
    data = load_all(out)
    have = {n: sum(r is not None for _, r in data[n]) for n in LISTS}
    total = {n: len(data[n]) for n in LISTS}
    print("extracted:", {n: f"{have[n]}/{total[n]}" for n in LISTS})
    short = [n for n in LISTS if have[n] < MIN_EXTRACTED * total[n]]
    if short:
        sys.exit(f"too many stars missing in {short}: rerun the controls stage")

    lib_path = os.path.join(out, "templates.npz")
    names, spt = templates.build(
        [(t["name"], t["class"], r) for t, r in data["templates"] if r is not None], lib_path)
    print(f"templates used: {len(names)}; M subtypes {sorted({int(s) for s in spt if s < 10})}")
    if len(names) < 25 or len({int(s) for s in spt if s < 10}) < 9:
        sys.exit("template library too thin")

    train, hold = [], []
    for n in ("ctrl_wdm", "ctrl_wd"):
        a, b = split([(t, r) for t, r in data[n] if r is not None])
        train += [(n, t, r) for t, r in a]
        hold += [(n, t, r) for t, r in b]

    pool = Pool(os.cpu_count(), initializer=init, initargs=(lib_path,))
    tr = pool.map(score, [(r, False) for _, _, r in train], 1)
    ok = [x for x in tr if x["ok"]]
    if len(ok) < 0.8 * len(tr):
        sys.exit(f"only {len(ok)} of {len(tr)} training controls could be scored")
    top = max(x["S"] for x in ok)
    thr = {k: max([x["S"] for x in ok if x["red"] == v], default=top)
           for k, v in (("nored", False), ("red", True))}
    frozen = dict(thresholds=thr, detect_sha256=sha(os.path.join(HERE, "detect.py")),
                  templates_sha256=sha(lib_path), seed=SEED, passed=False,
                  train_n={k: sum(x["red"] == v for x in ok)
                           for k, v in (("nored", False), ("red", True))})
    json.dump(frozen, open(frozen_path, "w"), indent=1)
    print("frozen:", frozen["thresholds"], frozen["train_n"])

    # ---- reported once, after freezing ----
    ho = pool.map(score, [(r, True) for _, _, r in hold], 1)
    fp = [detect.detected(x, thr) for x in ho]
    # the hump model was tuned on SMSS J1606, so it cannot count towards recovery
    pos = [(t, r) for t, r in data["pos"] if r is not None and "J160639" not in t["name"]]
    ps = pool.map(score, [(r, True) for _, r in pos], 1)
    usable = [x for x in ps if x["ok"] and x["sn"] >= 4]
    recovered = sum(detect.detected(x, thr) for x in usable)

    rng = np.random.default_rng(SEED)
    base = [r for (n, _, r), x in zip(hold, ho)
            if n == "ctrl_wd" and x["ok"] and not detect.detected(x, thr)]
    if not base:
        sys.exit("no holdout single WD available for injections")
    jobs, truth = [], []
    for amp in AMPS:
        for k in range(NINJ):
            B = float(np.exp(rng.uniform(np.log(10), np.log(60))))  # >= 2 harmonics in band
            jobs.append((inject(base[k % len(base)], B, amp, start=int(rng.integers(8))), False))
            truth.append((amp, B))
    inj = pool.map(score, jobs, 1)
    injection = {}
    for amp in AMPS:
        sel = [(x, B) for x, (a, B) in zip(inj, truth) if a == amp]
        det = [(x, B) for x, B in sel if detect.detected(x, thr)]
        err = [abs(x["B"] - B) / B for x, B in det]
        injection[str(amp)] = dict(
            n=len(sel), detected=len(det),
            detected_B_within_10pct=sum(e < 0.1 for e in err),
            median_abs_B_error_frac=float(np.median(err)) if err else None)

    shuf_in = [r for (_, r), x in zip(pos, ps) if detect.detected(x, thr)]
    shuf_in += [j[0] for j, x in zip(jobs, inj) if detect.detected(x, thr)][:40]
    sh = pool.map(score, [(shuffle(r, SEED + i), False) for i, r in enumerate(shuf_in)], 1)
    sh_det = sum(detect.detected(x, thr) for x in sh)
    pool.close()

    # spec: at most 2 percent, which for about 80 holdout stars means at most 1
    nfp, allowed = sum(fp), max(1, int(MAX_FP_FRAC * len(fp)))
    frac = recovered / len(usable) if usable else 0.0
    checks = dict(holdout_fp=bool(nfp <= allowed and sum(x["ok"] for x in ho) >= 0.8 * len(ho)),
                  recovery=bool(frac >= MIN_RECOVERY),
                  shuffle=bool(len(shuf_in) > 0 and sh_det <= 1))
    report = dict(
        thresholds=thr, holdout_n=len(ho), holdout_scored=sum(x["ok"] for x in ho),
        holdout_false_positives=nfp, allowed=allowed,
        positives_total=total["pos"], positives_extracted=len(pos),
        positives_usable=len(usable), positives_recovered=recovered,
        injection=injection, shuffled_tested=len(shuf_in), shuffled_detected=sh_det,
        checks=checks, passed=all(checks.values()),
        stars=[dict(set=n, name=t["name"], **x) for (n, t, _), x in zip(train, tr)]
        + [dict(set="holdout_" + n, name=t["name"], **x) for (n, t, _), x in zip(hold, ho)]
        + [dict(set="pos", name=t["name"], **x) for (t, _), x in zip(pos, ps)])
    json.dump(report, open(os.path.join(out, "report.json"), "w"), indent=1)
    frozen["passed"] = report["passed"]
    json.dump(frozen, open(frozen_path, "w"), indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "stars"}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
