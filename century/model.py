"""Phase 1 systematics model, statistics, false-alarm calibration on twins and injection-recovery (no network).
Steps (century/PLAN.md):
 1. per plate, a leave-one-out local zero point from the field ensemble: weighted ridge fit of (m - level) against
    catalogue blue magnitude and Gaia BP-RP, evaluated at the star's catalogue magnitude and colour; the star's own
    data never enter its own zero point, so an injected signal passes step 1 unchanged (removes plate zero points,
    magnitude and colour terms; the ensemble lies within 1-2 deg, so plate-position terms largely cancel);
 2. global additive corrections, fitted on comparison stars of the other cross-fit fold only: offsets per plate series x
    epoch block (block 1 = Menzel gap 1953-1969.5), and per series x colour, magnitude, plate-centre distance and
    distance from the plate limit;
 3. per star: century change D = late (>= 1969.5) minus early (< 1953) robust mean, the full-span weighted trend S, the
    within-era trends, and the strongest single episode E (5, 10, 20 yr windows); D and S are scored against the star's
    twins (location) and the excess systematic scatter of comparison stars of the other fold (scale).
Usage: python model.py OUTDIR SHARD1.pkl.gz [SHARD2.pkl.gz ...]"""
import os, sys, json, gzip, pickle, argparse, zlib
import numpy as np
import pandas as pd
from common import an, GAP_LO, GAP_HI, b_from_gaia

RIDGE_B, RIDGE_C = 1 / 0.10 ** 2, 1 / 0.20 ** 2   # prior precision of the per-plate magnitude and colour slopes
MIN_ENS_ON_PLATE = 5
CLIP_PLATE = 0.6        # mag from the plate median residual: such ensemble points do not enter the zero point
SIG_FLOOR = 0.05
CLUSTER_YR = 2.0
HUBER_C = 2.0
MIN_ERA_PTS, MIN_ERA_CL = 10, 3
EP_WINDOWS = (5.0, 10.0, 20.0)
Z_THR = 5.0             # |z| for D and S (pre-registered, PLAN.md)
FA_EPISODE = 0.0005     # per-star false-alarm target for the episode statistic (threshold set on the other fold)
MIN_BIN_PTS = 200
G_BINS = [9.0, 10.0, 11.0, 12.0, 13.0, 14.5]
AMPS = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0]
N_HOSTS = 4000


def fold_of(sid):
    return zlib.crc32(str(int(sid)).encode()) % 2


def block_of(t):
    return np.where(t < GAP_LO, 0, np.where(t < GAP_HI, 1, 2)).astype(np.int8)


# ---------------------------------------------------------------- step 1
def differential(stars):
    """stars: list of dicts with plate_id (int), m, col (Gaia BP-RP) and mag (catalogue B estimate, fixed).
    For each star s, every plate zero point is fitted on the OTHER stars only (their raw medians as levels, their own robust
    scatter as weights, clipping against the median of the others), and the regressors are catalogue quantities, so the
    correction of star s does not depend on star s's own data: a signal injected into s passes through unchanged.
    Returns list of corrected arrays (NaN where fewer than MIN_ENS_ON_PLATE others are on the plate)."""
    n = len(stars)
    pid = np.unique(np.concatenate([s["plate_id"] for s in stars]))
    P = len(pid)
    M = np.full((P, n), np.nan)
    for k, s in enumerate(stars):
        M[np.searchsorted(pid, s["plate_id"]), k] = s["m"]
    colr = np.array([s["col"] for s in stars], float)
    colr = np.where(np.isfinite(colr), colr, np.nanmedian(colr) if np.isfinite(colr).any() else 0.0)
    mag = np.array([s["mag"] for s in stars], float)
    L = np.nanmedian(M, axis=0)
    sig = np.maximum(1.4826 * np.nanmedian(np.abs(M - L), axis=0), SIG_FLOOR)
    U = np.c_[np.ones(n), mag - np.median(mag), colr - np.median(colr)]
    Y = M - L
    R = np.diag([1e-9, RIDGE_B, RIDGE_C])
    out = []
    for s in range(n):
        has = np.isfinite(M[:, s])
        o = np.r_[0:s, s + 1:n]
        Yo = Y[np.ix_(has, o)]
        med = np.nanmedian(np.where(np.isfinite(Yo), Yo, np.nan), axis=1, keepdims=True) if Yo.size else Yo
        good = np.isfinite(Yo) & (np.abs(Yo - med) <= CLIP_PLATE)
        W = np.where(good, 1.0 / sig[o] ** 2, 0.0); Y0 = np.where(good, Yo, 0.0)
        A = np.einsum("pk,ki,kj->pij", W, U[o], U[o]) + R
        B = np.einsum("pk,ki->pi", W * Y0, U[o])
        th = np.linalg.solve(A, B[..., None])[..., 0]
        zp = th @ U[s]
        c = np.full(P, np.nan)
        c[has] = np.where(good.sum(1) >= MIN_ENS_ON_PLATE, M[has, s] - zp, np.nan)
        out.append(c[np.searchsorted(pid, stars[s]["plate_id"])])
    return out


def cat_mag(meta):
    """Catalogue blue magnitude used as the per-plate magnitude regressor (APASS B if valid, else from Gaia G and BP-RP)."""
    b = meta.get("apass_b", np.nan)
    if np.isfinite(b) and 3 < b < 25: return float(b)
    c = meta.get("bp_rp", np.nan)
    return float(b_from_gaia(meta["G"], c)) if np.isfinite(c) else float(meta["G"]) + 0.6


# ---------------------------------------------------------------- statistics
def clusters(t):
    return np.floor((t - 1870.0) / CLUSTER_YR).astype(int)


def huber_mean(r, sig, cl, iters=6):
    """Robust weighted mean and its cluster-robust standard error; (nan, nan, n, ncl) if too few points."""
    n = len(r); ncl = len(np.unique(cl)) if n else 0
    if n < MIN_ERA_PTS or ncl < MIN_ERA_CL: return np.nan, np.nan, n, ncl
    w0 = 1 / sig ** 2; w = w0.copy(); mu = np.median(r)
    for _ in range(iters):
        mu = (w * r).sum() / w.sum()
        u = (r - mu) / sig; sc = max(an.mad_sigma(u), 1e-6); k = np.abs(u) / (HUBER_C * sc)
        w = w0 * np.where(k > 1, 1 / np.maximum(k, 1e-12), 1.0)
    mu = (w * r).sum() / w.sum()
    s = np.bincount(cl - cl.min(), weights=w * (r - mu))
    G = int((s != 0).sum())
    se = np.sqrt((s ** 2).sum() * G / max(G - 1, 1)) / w.sum()
    return float(mu), float(se), n, ncl


def episode(t, r, sig, cl):
    """Strongest single window offset (plain weighted means, cluster-robust errors). Returns (E, z, centre, width)."""
    best = (np.nan, 0.0, np.nan, np.nan)
    if len(t) < 30: return best
    w = 1 / sig ** 2; c0 = cl - cl.min(); nc = c0.max() + 1
    for W in EP_WINDOWS:
        if t.max() - t.min() < 2 * W: continue
        for tc in np.arange(t.min() + W / 2, t.max() - W / 2 + 1e-9, 1.0):
            ins = np.abs(t - tc) <= W / 2
            if ins.sum() < 5 or (~ins).sum() < 20: continue
            if len(np.unique(c0[ins])) < 2: continue
            mi = (w[ins] * r[ins]).sum() / w[ins].sum(); mo = (w[~ins] * r[~ins]).sum() / w[~ins].sum()
            si = np.bincount(c0[ins], weights=w[ins] * (r[ins] - mi), minlength=nc)
            so = np.bincount(c0[~ins], weights=w[~ins] * (r[~ins] - mo), minlength=nc)
            se = np.sqrt((si ** 2).sum() / w[ins].sum() ** 2 + (so ** 2).sum() / w[~ins].sum() ** 2)
            if se <= 0: continue
            z = (mi - mo) / se
            if abs(z) > abs(best[1]): best = (float(mi - mo), float(z), float(tc), float(W))
    return best


def star_stats(t, r, sig):
    cl = clusters(t)
    e, l = t < GAP_LO, t >= GAP_HI
    me, se_e, ne, _ = huber_mean(r[e], sig[e], cl[e])
    ml, se_l, nl, _ = huber_mean(r[l], sig[l], cl[l])
    D, sD = (ml - me, float(np.hypot(se_e, se_l))) if np.isfinite(me) and np.isfinite(ml) else (np.nan, np.nan)
    S, sS, _ = an.weighted_trend(t, r, sig)
    Sp, sSp, tp = an.weighted_trend(t[e], r[e], sig[e]) if e.sum() >= 10 else (np.nan, np.nan, np.nan)
    Sl, sSl, tl = an.weighted_trend(t[l], r[l], sig[l]) if l.sum() >= 10 else (np.nan, np.nan, np.nan)
    E, zE, tcE, wE = episode(t, r, sig, cl)
    return dict(D=D, sD=sD, n_early=int(e.sum()), n_late=int(l.sum()), S=S * 100, sS=sS * 100,
                S_pre=Sp * 100, t_pre=tp, S_post=Sl * 100, t_post=tl, E=E, zE=zE, tE=tcE, wE=wE)


def naive_wls(t, m, e):
    """Ordinary weighted least-squares slope (mag/century) and its formal t (as Lund et al. 2016 / Hippke et al. 2016)."""
    if len(t) < 10 or t.max() - t.min() < 5: return np.nan, np.nan
    w = 1 / np.maximum(e, 0.02) ** 2; tm = (w * t).sum() / w.sum(); x = t - tm
    b = (w * x * m).sum() / (w * x * x).sum()
    a = (w * m).sum() / w.sum(); res = m - a - b * x
    s2 = (w * res ** 2).sum() / (len(t) - 2)                 # scaled by the reduced chi2 (as a standard WLS)
    se = np.sqrt(s2 / (w * x * x).sum())
    return b * 100, b / se


def raw_stats(st):
    t, m, e = st["t"], st["m"].astype(float), st["e"].astype(float)
    S, tS = naive_wls(t, m, e)
    pre, post = t < 1970.0, t >= 1970.0
    Sp, tp = naive_wls(t[pre], m[pre], e[pre]); Sq, tq = naive_wls(t[post], m[post], e[post])
    a0 = st["aflag0"]
    Sa, ta = naive_wls(t[a0], m[a0], e[a0])
    step = float(np.median(m[post]) - np.median(m[pre])) if pre.sum() > 10 and post.sum() > 10 else np.nan
    return dict(raw_S=S, raw_t=tS, raw_S_pre1970=Sp, raw_t_pre1970=tp, raw_S_post1970=Sq, raw_t_post1970=tq,
                raw_S_aflag0=Sa, raw_t_aflag0=ta, raw_step1970=step, n_minimal=int(len(t)))


# ---------------------------------------------------------------- step 2
def bins_for(P):
    P["colbin"] = np.digitize(P.col.values, [0.6, 0.9, 1.3]).astype(np.int8)
    P["magbin"] = np.digitize(P.L.values, [10.5, 11.5, 12.5, 13.5]).astype(np.int8)
    P["radbin"] = np.digitize(np.nan_to_num(P.cdist.values, nan=99), [4, 8, 12, 16]).astype(np.int8)
    P["limbin"] = np.digitize(P.lim.values - P.L.values, [1.0, 1.5, 2.0, 3.0]).astype(np.int8)   # star level, not the point
    return P


TERMS = ["block", "colbin", "magbin", "radbin", "limbin"]


def fit_corrections(P, iters=3):
    r = np.clip(P.r.values, -0.5, 0.5)
    terms = {k: np.zeros(len(P)) for k in TERMS}; tabs = {}
    for _ in range(iters):
        for k in TERMS:
            part = r - sum(terms[j] for j in TERMS if j != k)
            g = pd.DataFrame(dict(s=P.ser.values, b=P[k].values, v=part)).groupby(["s", "b"])["v"].agg(["median", "size"])
            g = g[g["size"] >= MIN_BIN_PTS]["median"]
            tabs[k] = g
            idx = pd.MultiIndex.from_arrays([P.ser.values, P[k].values])
            terms[k] = g.reindex(idx).fillna(0.0).values
    return tabs


def apply_corrections(P, tabs):
    tot = np.zeros(len(P))
    for k in TERMS:
        idx = pd.MultiIndex.from_arrays([P.ser.values, P[k].values])
        tot += tabs[k].reindex(idx).fillna(0.0).values
    return tot


# ---------------------------------------------------------------- scoring
def gbin(G):
    return int(np.clip(np.digitize(G, G_BINS) - 1, 0, len(G_BINS) - 2))


def scale_tables(df):
    """Per fold, G bin and location method (twins / fold-bin median): location and excess systematic scatter of D and S
    among comparison stars."""
    out = {}
    for f in (0, 1):
      for lm in ("twins", "fold_bin"):
        for b in range(len(G_BINS) - 1):
            n = df[(df.role == "comparison") & (df.fold == f) & (df.gb == b) & (df.lm == lm)]
            for q in ("D", "S"):
                v = n[[q, "s" + q, "loc" + q]].dropna()
                if len(v) < 20: out[(f, b, q, lm)] = (np.nan, np.nan); continue
                dev = v[q] - v["loc" + q]
                excess = (1.4826 * np.median(np.abs(dev - np.median(dev)))) ** 2 - np.median(v["s" + q] ** 2)
                out[(f, b, q, lm)] = (float(np.median(dev)), float(np.sqrt(max(excess, 0.0))))
    return out


def z_scores(row, tabs):
    of = 1 - row["fold"]
    z = {}
    for q in ("D", "S"):
        bias, ssys = tabs.get((of, row["gb"], q, row["lm"]), (np.nan, np.nan))
        if not np.isfinite(ssys):   # too few comparison stars: the largest scale of that statistic (conservative)
            ssys = np.nanmax([v[1] for k, v in tabs.items() if k[2] == q] + [0.0])
        z["z" + q] = (row[q] - row["loc" + q]) / np.sqrt(row["s" + q] ** 2 + ssys ** 2)
    return z


def flagged(zD, zS, zE, thrE):
    return (np.abs(np.nan_to_num(zD)) >= Z_THR) | (np.abs(np.nan_to_num(zS)) >= Z_THR) | (np.abs(np.nan_to_num(zE)) >= thrE)


def inject(t, kind, A, rng):
    if kind == "linear": return A * (t - 1940.0) / 100.0
    if kind == "step": return A * (t >= rng.uniform(1900, 1985))
    L = rng.choice([5.0, 10.0, 20.0]); t0 = rng.uniform(t.min(), max(t.min(), t.max() - L))
    return A * ((t >= t0) & (t <= t0 + L))


# ---------------------------------------------------------------- injection worker (fork: reads _INJ)
_INJ = {}


def _inject_host(job):
    sid, seed = job
    rng = np.random.default_rng(int(seed)); h = _INJ["hosts"].loc[sid]; tabs = _INJ["tabs"]
    g = _INJ["lcs"][sid]; t = g.t.values; o = np.argsort(t); t = t[o]; r = g.r2.values[o]; sg = g.sig.values[o]
    base = dict(h); out = []
    for kind in ("linear", "step", "episode"):
        for A in AMPS:
            for sgn in (1, -1):
                s = star_stats(t, r + sgn * inject(t, kind, A, rng), sg)
                row = dict(base); row.update(s)
                zz = z_scores(row, tabs)
                det = bool(flagged(zz["zD"], zz["zS"], s["zE"], h.thrE))
                detc = bool(abs(np.nan_to_num(zz["zD"])) >= Z_THR or abs(np.nan_to_num(zz["zS"])) >= Z_THR)
                out.append(dict(sid=sid, G=h.G, gb=h.gb, kind=kind, A=A, sign=sgn, det=det, det_century=detc))
    return out


# ---------------------------------------------------------------- main
def excluded_ids(shards):
    """Source ids of every star in the given shard files (used to keep Phase 1 stars out of fresh test fields)."""
    ids = set()
    for p in shards:
        ids |= set(pickle.load(gzip.open(p))["stars"].keys())
    return ids


def build(shards, exclude=None):
    """Steps 1-3 and the twin z-scores for the given shard files (no injection, no thresholds on D or S). Stars whose
    source id is in `exclude` are removed from every field, and fields whose target is excluded are dropped."""
    stars, fields, fails, meta = {}, [], {}, dict(shards=[])
    for p in shards:
        d = pickle.load(gzip.open(p))
        stars.update(d["stars"]); fields += d["fields"]; fails.update(d["fails"])
        meta["shards"].append(dict(file=os.path.basename(p), done=d["done"], n_targets=d["n_targets"], n_fields=len(d["fields"]),
                                   api_calls=d["api_calls"], stats=d["stats"]))
    if exclude:
        n0, f0 = len(stars), len(fields)
        fields = [f for f in fields if f["target"] not in exclude]
        for f in fields: f["members"] = [m for m in f["members"] if m not in exclude]
        stars = {k: v for k, v in stars.items() if k not in exclude}
        meta["excluded"] = dict(stars=n0 - len(stars), fields=f0 - len(fields))
        print("excluded", meta["excluded"], flush=True)
    print(len(stars), "stars", len(fields), "fields", flush=True)
    plate_ids = {}
    for s in stars.values():
        s["plate_id"] = np.array([plate_ids.setdefault(p, len(plate_ids)) for p in s["plate"]])
    targets = {f["target"]: f for f in fields}
    # each star is evaluated once: as a target in its own field, else in the first field that holds it
    home = {}
    for f in fields:
        home.setdefault(f["target"], f["name"])
    for f in fields:
        for sid in f["members"]: home.setdefault(sid, f["name"])
    fby = {f["name"]: f for f in fields}
    rows, pts, ser_code = [], [], {}
    for f in fields:
        ids = [f["target"]] + [m for m in f["members"] if m != f["target"]]
        ev = [sid for sid in ids if home.get(sid) == f["name"]]
        if not ev: continue
        sub = []
        for sid in ids:
            s = stars[sid]; k = s["frozen"]
            sub.append(dict(plate_id=s["plate_id"][k], m=s["m"][k].astype(float), col=s["meta"]["bp_rp"], mag=cat_mag(s["meta"])))
        corr = differential(sub)
        for j, sid in enumerate(ids):
            if sid not in ev: continue
            s = stars[sid]; k = s["frozen"]; c = corr[j]; ok = np.isfinite(c)
            if ok.sum() < 30: continue
            L = float(np.median(c[ok]))
            G = s["meta"]["G"]; colr = s["meta"]["bp_rp"]
            tw = [m for m in ids if m != sid and abs(stars[m]["meta"]["G"] - G) <= 0.5
                  and abs(np.nan_to_num(stars[m]["meta"]["bp_rp"] - colr, nan=9)) <= 0.2]
            role = "target" if sid in targets else "comparison"
            rows.append(dict(sid=sid, field=f["name"], role=role, sample=targets[sid]["sample"] if role == "target" else "",
                             name=targets[sid]["name"] if role == "target" else "", G=G, bp_rp=colr, L=L, fold=fold_of(sid),
                             twins=tw, n_clean=int(ok.sum()), **raw_stats(s)))
            ser = np.array([ser_code.setdefault(x, len(ser_code)) for x in s["series"][k][ok]], np.int16)
            pts.append(pd.DataFrame(dict(sid=sid, t=s["t"][k][ok], r=(c[ok] - L).astype(np.float32), m=s["m"][k][ok],
                                         ser=ser, cdist=s["cdist"][k][ok], lim=s["lim"][k][ok])))
    df = pd.DataFrame(rows).set_index("sid", drop=False)
    P = pd.concat(pts, ignore_index=True)
    P["L"] = df.L.reindex(P.sid).values; P["col"] = df.bp_rp.reindex(P.sid).fillna(0.8).values
    P["fold"] = df.fold.reindex(P.sid).values; P["role"] = df.role.reindex(P.sid).values
    P["block"] = block_of(P.t.values); P = bins_for(P)
    print(len(df), "evaluated stars", len(P), "points", flush=True)
    # step 2, cross-fitted
    P["r2"] = np.nan
    ctabs = {}
    for f in (0, 1):
        tab = fit_corrections(P[(P.role == "comparison") & (P.fold != f)])
        ctabs[f] = tab
        sel = P.fold == f
        P.loc[sel, "r2"] = P.r.values[sel] - apply_corrections(P[sel], tab)
    P["sig"] = an.DEFAULT_SIG
    for f in (0, 1):   # point scatter per series x magnitude bin, from comparison stars of the other fold
        Q = P[(P.role == "comparison") & (P.fold != f)]
        st_ = Q.groupby(["ser", "magbin"])["r2"].agg(lambda v: 1.4826 * np.median(np.abs(v - np.median(v))))
        st_ = st_[Q.groupby(["ser", "magbin"]).size() >= 100].clip(lower=SIG_FLOOR)
        sel = (P.fold == f).values
        P.loc[sel, "sig"] = st_.reindex(pd.MultiIndex.from_arrays([P.ser.values[sel], P.magbin.values[sel]])).fillna(an.DEFAULT_SIG).values
    # step 3
    lcs = {sid: g for sid, g in P.groupby("sid")}
    st1 = {}
    for sid, g in lcs.items():
        t = g.t.values; o = np.argsort(t)
        st1[sid] = dict(**{"c_" + k: v for k, v in star_stats(t[o], g.r.values[o], g.sig.values[o]).items()},
                        **star_stats(t[o], g.r2.values[o], g.sig.values[o]))
    df = df.join(pd.DataFrame.from_dict(st1, orient="index"))
    df["gb"] = [gbin(x) for x in df.G]
    for q in ("D", "S"):
        med = df[q].to_dict()
        df["loc" + q] = [np.nanmedian([med.get(m, np.nan) for m in tw]) if np.isfinite([med.get(m, np.nan) for m in tw]).sum() >= 5
                         else np.nan for tw in df.twins]
    # stars without 5 evaluated twins: location = median over comparison stars of the other fold in the same G bin
    df["lm"] = np.where(df.locD.notna() & df.locS.notna(), "twins", "fold_bin")
    for q in ("D", "S"):
        fb = df[df.role == "comparison"].groupby(["fold", "gb"])[q].median()
        miss = (df.lm == "fold_bin").values
        df.loc[miss, "loc" + q] = [fb.get((1 - f, b), 0.0) for f, b in zip(df.fold[miss], df.gb[miss])]
    tabs = scale_tables(df)
    z = pd.DataFrame([z_scores(r, tabs) for _, r in df.iterrows()], index=df.index)
    df = df.join(z)
    df["testable"] = df.D.notna()
    return dict(df=df, P=P, lcs=lcs, tabs=tabs, ctabs=ctabs, meta=meta, fails=fails, ser_code=ser_code)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("shards", nargs="+")
    ap.add_argument("--hosts", type=int, default=N_HOSTS)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    B = build(a.shards)
    df, P, lcs, tabs, ctabs, meta, fails, ser_code = (B[k] for k in ("df", "P", "lcs", "tabs", "ctabs", "meta", "fails", "ser_code"))
    thrE = {}
    for f in (0, 1):
        v = np.abs(df[(df.role == "comparison") & (df.fold != f)].zE.dropna().values)
        thrE[f] = float(np.quantile(v, 1 - FA_EPISODE)) if len(v) > 100 else 8.0
    df["thrE"] = [thrE[f] for f in df.fold]
    df["flag"] = flagged(df.zD, df.zS, df.zE, df.thrE)
    null = df[df.role == "comparison"]
    # ---------------- injection-recovery on comparison stars
    hosts = null[null.testable & ~null.flag]
    hosts = hosts.sample(min(a.hosts, len(hosts)), random_state=1) if len(hosts) else hosts
    global _INJ
    _INJ = dict(lcs=lcs, tabs=tabs, hosts=hosts)
    seeds = np.random.default_rng(20261212).integers(0, 2 ** 31, len(hosts))
    jobs = list(zip(hosts.index, seeds))
    import multiprocessing as mp
    with mp.get_context("fork").Pool(max(1, min(4, os.cpu_count() or 1))) as pool:
        inj = [x for part in pool.imap_unordered(_inject_host, jobs, chunksize=20) for x in part]
    inj = pd.DataFrame(inj)
    summary = report(df, null, inj, tabs, thrE, meta, fails, ctabs)
    json.dump(summary, open(os.path.join(a.outdir, "summary.json"), "w"), indent=1, default=float)
    cols = [c for c in df.columns if c not in ("twins",)]
    df[cols].to_csv(os.path.join(a.outdir, "stars_phase1.csv"), index=False)
    if len(inj):
        inj.groupby(["kind", "A", "sign", "gb"])[["det", "det_century"]].mean().reset_index().to_csv(
            os.path.join(a.outdir, "recovery.csv"), index=False)
    inv = {v: k for k, v in ser_code.items()}
    for f, tab in ctabs.items():
        if not tab: continue
        c = pd.concat({k: v for k, v in tab.items()}, names=["term", "series", "bin"]).rename("offset").reset_index()
        c["series"] = c.series.map(inv); c.to_csv(os.path.join(a.outdir, f"corrections_fold{f}.csv"), index=False)
    figures(a.outdir, df, P, inj)
    print(json.dumps(summary["gate"], indent=1, default=float))


def robust_sd(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return float(1.4826 * np.median(np.abs(v - np.median(v)))) if len(v) > 5 else np.nan


def report(df, null, inj, tabs, thrE, meta, fails, ctabs):
    S = {}
    S["data"] = dict(meta, n_fields=int(df.field.nunique()), n_evaluated=int(len(df)), n_null=int(len(null)),
                     n_targets=int((df.role == "target").sum()), fails=pd.Series(fails).str.split(":").str[0].value_counts().to_dict(),
                     samples=df[df.role == "target"]["sample"].value_counts().to_dict())
    # reproduction: raw literature-style slopes vs corrected
    rep = {}
    for nm, d in [("null", null), ("tycho_f3", df[df["sample"] == "tycho_f3"]), ("kepler_lund", df[df["sample"] == "kepler_lund"]),
                  ("kepler_hip", df[df["sample"] == "kepler_hip"])]:
        if not len(d): continue
        rep[nm] = dict(n=int(len(d)),
                       raw_full_t_sd=robust_sd(d.raw_t), raw_full_frac_t3=float((np.abs(d.raw_t) > 3).mean()),
                       raw_full_frac_t5=float((np.abs(d.raw_t) > 5).mean()), raw_full_median_slope=float(np.nanmedian(d.raw_S)),
                       raw_split1970_t_sd=robust_sd(np.r_[d.raw_t_pre1970, d.raw_t_post1970]),
                       raw_split1970_frac_t5=float(np.nanmean(np.abs(np.r_[d.raw_t_pre1970, d.raw_t_post1970]) > 5)),
                       raw_step1970_median=float(np.nanmedian(d.raw_step1970)),
                       step1_only_D_over_sD_sd=robust_sd(d.c_D / d.c_sD), corrected_D_over_sD_sd=robust_sd(d.D / d.sD),
                       corrected_zD_sd=robust_sd(d.zD), corrected_zS_sd=robust_sd(d.zS),
                       corrected_frac_zD5=float((np.abs(d.zD) >= 5).mean()), corrected_frac_zS5=float((np.abs(d.zS) >= 5).mean()),
                       frac_testable=float(d.testable.mean()))
    S["reproduction"] = rep
    keys = ["name", "sample", "G", "bp_rp", "n_minimal", "n_clean", "raw_S", "raw_t", "raw_S_pre1970", "raw_t_pre1970", "raw_S_post1970",
            "raw_t_post1970", "raw_step1970", "c_D", "c_sD", "D", "sD", "zD", "S", "sS", "zS", "S_pre", "t_pre", "S_post", "t_post",
            "n_early", "n_late"]   # no flag or episode fields for named stars in the public summary
    k = df[df.name == "KIC8462852"]
    S["KIC8462852"] = {c: (k.iloc[0][c] if c in k else None) for c in keys} if len(k) else "not evaluated"
    lund_t1 = ["TYC6727-524-1", "TYC6174-949-1", "TYC5531-1038-1", "TYC5554-1593-1", "TYC6178-821-1", "TYC6749-508-1",
               "TYC6160-274-1", "TYC5554-1017-1", "TYC6165-1434-1", "KIC3868420", "KIC11802860", "KIC6366512", "KIC9909362"]
    pub = df[df.name.isin(lund_t1)]
    S["published_trend_stars"] = {r["name"]: {c: r[c] for c in keys[1:]} for _, r in pub.iterrows()}
    # limits and false alarms
    lim = {}
    for b in range(len(G_BINS) - 1):
        n = null[(null.gb == b) & null.testable]
        if len(n) < 20: continue
        ss = np.array([tabs.get((1 - f, b, "D", m), (np.nan, np.nan))[1] for f, m in zip(n.fold, n.lm)])
        lim[f"G{G_BINS[b]:g}-{G_BINS[b+1]:g}"] = dict(
            n_null=int(len(n)), frac_testable=float(null[null.gb == b].testable.mean()),
            D_sys_scatter=float(np.nanmedian(ss)), D_stat_median=float(np.median(n.sD)),
            D_5sigma_limit=float(Z_THR * np.nanmedian(np.sqrt(n.sD ** 2 + ss ** 2))),
            S_5sigma_limit=float(Z_THR * np.nanmedian(np.sqrt(n.sS ** 2 + np.array([tabs.get((1 - f, b, "S", m), (np.nan, np.nan))[1] for f, m in zip(n.fold, n.lm)]) ** 2))),
            FA_any=float(n.flag.mean()), FA_D=float((np.abs(n.zD) >= Z_THR).mean()), FA_S=float((np.abs(n.zS) >= Z_THR).mean()))
    S["limits_by_G"] = lim
    nt = null[null.testable]
    S["false_alarm"] = dict(n_null_testable=int(len(nt)), FA_any=float(nt.flag.mean()), n_flag=int(nt.flag.sum()),
                            FA_century=float(((np.abs(nt.zD) >= Z_THR) | (np.abs(nt.zS) >= Z_THR)).mean()),
                            FA_all_null=float(null.flag.mean()), thrE=thrE,
                            by_location={m: dict(n=int((nt.lm == m).sum()), FA_any=float(nt[nt.lm == m].flag.mean()) if (nt.lm == m).any() else None)
                                         for m in ("twins", "fold_bin")})
    rec = {}
    if len(inj):
        for (kind, A, gb), g in inj.groupby(["kind", "A", "gb"]):
            rec.setdefault(kind, {}).setdefault(f"G{G_BINS[gb]:g}-{G_BINS[gb+1]:g}", {})[f"{A:g}"] = \
                [round(float(g.det.mean()), 3), round(float(g.det_century.mean()), 3), int(len(g))]
    S["recovery"] = rec
    S["recovery_note"] = "[any-rule recovery, century-rule (D or S) recovery, n injections]; fades and brightenings pooled"
    g12 = inj[(inj.G <= 12.0) & (inj.A == 0.2) & inj.kind.isin(["linear", "step"])] if len(inj) else inj
    per = g12.groupby(["kind", "sign"]).det.mean() if len(g12) else pd.Series(dtype=float)
    rec02 = float(per.min()) if len(per) == 4 else np.nan      # the weakest of linear/step x fade/brighten
    fa = S["false_alarm"]["FA_any"]
    rep_ok = bool(rep.get("null", {}).get("raw_full_t_sd", 0) >= 1.5)
    kk = S["KIC8462852"]
    kic_ok = isinstance(kk, dict) and np.isfinite(kk.get("zD", np.nan)) and abs(kk["zD"]) < 3 and abs(kk.get("zS", 0)) < 3
    S["gate"] = dict(recovery_0p2_G_le_12=rec02, recovery_0p2_by_kind_sign={f"{k}_{'fade' if sg > 0 else 'brighten'}": float(v)
                                                                          for (k, sg), v in per.items()}, n_inj=int(len(g12)), FA_any=fa,
                     go=bool(np.isfinite(rec02) and rec02 >= 0.5 and fa <= 0.002),
                     raw_trends_excess_reproduced=rep_ok, kic8462852_consistent_with_constant_after_correction=bool(kic_ok),
                     rule="GO if recovery of 0.2 mag linear (per century) and step changes, fades and brightenings, at G <= 12 is >= 0.5 "
                          "with the any-rule false-alarm rate on comparison stars <= 0.002 (PLAN.md)")
    return S


def figures(outdir, df, P, inj):
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    except ImportError:
        return
    k = df[df.name == "KIC8462852"]
    if len(k):
        sid = k.index[0]; g = P[P.sid == sid].sort_values("t")
        fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
        ax[0].plot(g.t, g.r + g.L, ".", ms=2, color="0.4"); ax[0].invert_yaxis(); ax[0].set_ylabel("step 1 (differential)")
        ax[1].plot(g.t, g.r2, ".", ms=2, color="C0"); ax[1].invert_yaxis(); ax[1].set_ylabel("steps 1+2 residual")
        for x in ax: x.axvspan(GAP_LO, GAP_HI, color="orange", alpha=0.15)
        ax[1].set_xlabel("year"); fig.suptitle(f"KIC 8462852: D={k.D.iloc[0]:+.3f}+-{k.sD.iloc[0]:.3f} mag, zD={k.zD.iloc[0]:+.1f}")
        fig.savefig(os.path.join(outdir, "kic8462852.png"), dpi=110); plt.close(fig)
    null = df[df.role == "comparison"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    bins = np.linspace(-10, 10, 81)
    ax[0].hist(null.raw_t.clip(-10, 10), bins, histtype="step", label="raw WLS slope t")
    ax[0].hist(np.r_[null.raw_t_pre1970, null.raw_t_post1970].clip(-10, 10), bins, histtype="step", label="raw, split 1970")
    ax[0].hist(null.zS.clip(-10, 10), bins, histtype="step", label="corrected zS")
    ax[0].hist(null.zD.clip(-10, 10), bins, histtype="step", label="corrected zD")
    x = np.linspace(-10, 10, 400); ax[0].plot(x, len(null) * 0.25 * np.exp(-x ** 2 / 2) / np.sqrt(2 * np.pi), "k:", label="N(0,1)")
    ax[0].set_yscale("log"); ax[0].legend(fontsize=7); ax[0].set_title("comparison stars")
    if len(inj):
        for kind in ("linear", "step", "episode"):
            g = inj[(inj.kind == kind) & (inj.G <= 12)].groupby("A").det.mean()
            ax[1].plot(g.index, g.values, "o-", label=kind + " (G<=12)")
        ax[1].axhline(0.5, color="0.7", ls=":"); ax[1].set_xlabel("injected amplitude (mag; linear: mag/century)")
        ax[1].set_ylabel("recovered fraction"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "phase1_overview.png"), dpi=110); plt.close(fig)


if __name__ == "__main__":
    main()
