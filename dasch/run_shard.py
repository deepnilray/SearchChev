"""Process one nside=64 HEALPix pixel (~0.84 deg2): Gaia targets -> DASCH light curves -> metrics -> candidates.
Usage: python run_shard.py PIX OUTDIR [--max-stars N] [--cache-lc]"""
import sys, os, json, time, argparse, gzip, pickle
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import catalogs as cat
from dasch_api import Client, ConeTooBig
import analysis as an

R_CONE = 1000.0          # arcsec
MATCH_ARCSEC = 3.0
NEIGHBOUR_ARCSEC = 30.0
VSX_MATCH_ARCSEC = 5.0
MAX_STARS_DEFAULT = 6000


def mag_consistent(g, bp_rp, stdmag, tol=1.2):
    """APASS stdmag (blue) must be within tol of the B magnitude expected from Gaia G and BP-RP, else the crossmatch is wrong."""
    if not (np.isfinite(bp_rp) and 0 < stdmag < 30): return True
    c = float(np.clip(bp_rp, -0.3, 3.0))
    b_est = float(cat.gaia_v(g, c)) + float(np.clip(0.78 * c, -0.2, 1.9))
    return abs(stdmag - b_est) <= tol


def xyz(ra, dec):
    ra = np.radians(ra); dec = np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def chord(arcsec):
    return 2 * np.sin(np.radians(arcsec / 3600.0) / 2)


def cones_for(tg, c, R=R_CONE, step_fac=1.35):
    n_half = int(np.ceil(0.75 / (R * step_fac / 3600.0)))
    """Cone centres on a tangent grid covering the targets; cones that contain no target are skipped."""
    ra0 = np.median(tg.ra); dec0 = np.median(tg.dec)
    step = R * step_fac / 3600.0
    n = n_half
    cs = []
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            dec = dec0 + j * step; ra = ra0 + i * step / max(np.cos(np.radians(dec0)), 0.05)
            if abs(dec) > 90: continue
            cs.append((ra % 360, dec))
    cs = np.array(cs)
    tree = cKDTree(xyz(tg.ra.values, tg.dec.values))
    keep = [tuple(x) for x in cs if len(tree.query_ball_point(xyz(*x[None, :].T)[0], chord(R * 1.0))) > 0]
    return keep


def query_cone(c, ra, dec, R, depth=0):
    try:
        return c.querycat(ra, dec, R)
    except ConeTooBig:
        if depth > 3: raise
        out = []
        d = R / 2 / 3600.0
        for dx, dy in [(-1, -1), (-1, 1), (1, -1), (1, 1)]:
            out += query_cone(c, ra + dx * d / max(np.cos(np.radians(dec)), 0.05), dec + dy * d, R * 0.6, depth + 1)
        return out


def cone_radius(ctx_density):
    """Cone radius (arcsec) so that a cone holds ~4000 APASS sources (about 3x the Gaia G<16 density); 120..1000 arcsec."""
    area = 4000.0 / (3.0 * max(ctx_density, 1.0))
    return float(np.clip(np.sqrt(area / np.pi) * 3600.0, 120.0, R_CONE))


def apass_sources(c, tg, R=R_CONE):
    rows = {}
    for (ra, dec) in cones_for(tg, c, R):
        for r in query_cone(c, ra, dec, R):
            rows[r["ref_number"]] = r
    df = pd.DataFrame(list(rows.values()))
    for k in ["ra_deg", "dec_deg", "stdmag", "pm_ra_masyr", "pm_dec_masyr", "gsc_bin_index"]:
        df[k] = pd.to_numeric(df[k], errors="coerce")
    return df


def crossmatch(tg, ap):
    """Propagate Gaia (epoch 2017.5) to 2000 and match nearest APASS source within 3 arcsec."""
    dt = -17.5
    ra = tg.ra.values + np.nan_to_num(tg.pmra.values) * dt / 3.6e6 / np.cos(np.radians(tg.dec.values))
    dec = tg.dec.values + np.nan_to_num(tg.pmdec.values) * dt / 3.6e6
    tree = cKDTree(xyz(ap.ra_deg.values, ap.dec_deg.values))
    d, i = tree.query(xyz(ra, dec), k=2)
    ok = d[:, 0] < chord(MATCH_ARCSEC)
    amb = d[:, 1] < chord(MATCH_ARCSEC)
    return np.where(ok, i[:, 0], -1), amb


def neighbour_flags(tg, ctx):
    tree = cKDTree(xyz(ctx.ra.values, ctx.dec.values))
    flag = np.zeros(len(tg), bool); nn = np.full(len(tg), np.nan)
    for k, (ra, dec, g, sid) in enumerate(zip(tg.ra, tg.dec, tg.phot_g_mean_mag, tg.source_id)):
        for j in tree.query_ball_point(xyz(ra, dec)[0] if False else xyz(np.array([ra]), np.array([dec]))[0], chord(NEIGHBOUR_ARCSEC)):
            if ctx.source_id.values[j] == sid: continue
            if ctx.phot_g_mean_mag.values[j] < g + 1.5:
                flag[k] = True; nn[k] = np.nanmin([nn[k], 3600 * np.degrees(2 * np.arcsin(np.linalg.norm(
                    xyz(np.array([ra]), np.array([dec]))[0] - xyz(ctx.ra.values[j:j+1], ctx.dec.values[j:j+1])[0]) / 2))])
    return flag, nn


def vsx_match(tg, vsx):
    """VSX entry within 5 arcsec whose maximum magnitude is plausible for the Gaia star (G-4 < max < G+2.5):
    this rejects faint VSX variables that happen to lie next to a bright target."""
    out = [None] * len(tg)
    if vsx.empty: return out
    v = vsx.dropna(subset=["ra", "dec"]).reset_index(drop=True)
    tree = cKDTree(xyz(v.ra.values, v.dec.values))
    for k in range(len(tg)):
        g = tg.phot_g_mean_mag.values[k]
        for j in tree.query_ball_point(xyz(tg.ra.values[k:k+1], tg.dec.values[k:k+1])[0], chord(VSX_MATCH_ARCSEC)):
            r = v.iloc[j]
            if np.isfinite(r.vmax) and not (g - 4.0 < r.vmax < g + 2.5): continue
            out[k] = (r.Name, r.Type, r.vmax, r.amp, r.Period); break
    return out


def run(pix, outdir, max_stars=MAX_STARS_DEFAULT, cache_lc=False, time_budget_s=None, seed=1, deadline=None, est_s_per_star=0.8):
    t0 = time.time()
    os.makedirs(outdir, exist_ok=True)
    c = Client()
    tg, ctx = cat.gaia_context(pix)
    n_all = len(tg)
    vsx = cat.vsx_cone(*[x.deg for x in cat.HP.healpix_to_lonlat(pix)], 0.8)
    vm_all = vsx_match(tg, vsx)
    tg = tg.assign(_vsx=[v is not None for v in vm_all])
    sub = 1.0
    if n_all > max_stars:   # random subsample, but every known variable is kept (positive controls)
        keep = tg[tg._vsx]; rest = tg[~tg._vsx].sample(max(max_stars - len(keep), 0), random_state=seed)
        tg = pd.concat([keep, rest]).sort_values("source_id").reset_index(drop=True); sub = len(tg) / n_all
    vm = vsx_match(tg, vsx)
    dens = len(ctx[ctx.pix == pix]) / 0.84
    ap = apass_sources(c, tg, cone_radius(dens))
    mi, amb = crossmatch(tg, ap)
    nb_flag, nb_d = neighbour_flags(tg, ctx)
    shared = pd.Series(mi).where(lambda x: x >= 0).duplicated(keep=False).values   # two Gaia stars on one APASS source
    t_prep = time.time() - t0
    if deadline and time.time() + est_s_per_star * int((mi >= 0).sum()) > deadline:
        return None   # would not finish inside this job: leave the pixel for the next run
    stars = []; skipped = dict(no_apass=0, few_clean=0, api_err=0, shared_apass=0, mag_mismatch=0)
    t_lc0 = time.time(); n_fetch = 0
    for k, row in tg.iterrows():
        if time_budget_s and time.time() - t0 > time_budget_s: break
        if mi[k] < 0: skipped["no_apass"] += 1; continue
        if shared[k]: skipped["shared_apass"] += 1; continue
        a = ap.iloc[mi[k]]
        if not mag_consistent(row.phot_g_mean_mag, row.bp_rp, a.stdmag): skipped["mag_mismatch"] += 1; continue
        try:
            lc = c.lightcurve(a.gsc_bin_index, a.ref_number)
        except Exception as e:
            skipped["api_err"] += 1; print("lc fail", row.source_id, e, file=sys.stderr); continue
        n_fetch += 1
        cl = an.clean_lightcurve(lc)
        if len(cl["t"]) < an.MIN_CLEAN: skipped["few_clean"] += 1; continue
        cl.update(g=float(row.phot_g_mean_mag), source_id=int(row.source_id), ra=float(row.ra), dec=float(row.dec),
                  bp_rp=float(row.bp_rp) if np.isfinite(row.bp_rp) else np.nan, ruwe=float(row.ruwe),
                  neighbour=bool(nb_flag[k]), nb_dist=float(nb_d[k]) if np.isfinite(nb_d[k]) else np.nan,
                  apass_dup=bool(amb[k]), vsx=vm[k], n_raw=len(lc["date_jd"]),
                  modern=dict(apass=float(a.stdmag) if 0 < float(a.stdmag) < 30 else np.nan,
                              gaia_v=float(cat.gaia_v(row.phot_g_mean_mag, row.bp_rp)) if np.isfinite(row.bp_rp) else np.nan))
        stars.append(cl)
    t_lc = time.time() - t_lc0
    attempted = n_fetch + skipped["api_err"]
    if attempted == 0 or skipped["api_err"] > 0.02 * attempted:   # outage or empty answer: leave the pixel undone so it is retried
        raise RuntimeError(f"pixel {pix}: {skipped['api_err']} API errors of {attempted} light-curve requests; not marking done")
    if cache_lc:
        with gzip.open(os.path.join(outdir, "clean_lcs.pkl.gz"), "wb") as f: pickle.dump(stars, f)
    return finish(pix, outdir, stars, dict(n_gaia_targets=n_all, subsample_fraction=sub, n_targets_used=len(tg),
                  n_lc_fetched=n_fetch, skipped=skipped, seconds_prep=t_prep, seconds_lc=t_lc,
                  stars_per_hour=3600.0 * n_fetch / max(t_lc, 1), api_calls=c.n_calls, api_retries=c.n_retries,
                  n_vsx_in_pixel=len(vsx)), vsx)


def finish(pix, outdir, stars, info, vsx=None):
    os.makedirs(outdir, exist_ok=True)
    stars_a, metrics, table, _ctx = an.analyse_field(stars)
    rows = []
    for st, m in zip(stars_a, metrics):
        d = {k: v for k, v in m.items() if k != "classes"}
        d.update(classes="|".join(m["classes"]), ra=st["ra"], dec=st["dec"], bp_rp=st["bp_rp"], ruwe=st["ruwe"],
                 neighbour=st["neighbour"], nb_dist=st["nb_dist"], apass_dup=st["apass_dup"], n_raw=st["n_raw"],
                 known=st["vsx"][0] if st["vsx"] else "", known_type=st["vsx"][1] if st["vsx"] else "",
                 known_vsx_max=st["vsx"][2] if st["vsx"] else np.nan, known_amp=st["vsx"][3] if st["vsx"] else np.nan,
                 known_period=st["vsx"][4] if st["vsx"] else np.nan)
        rows.append(d)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, "metrics.csv.gz"), index=False)
    pd.DataFrame(table, columns=["metric", "mag_bin", "n_comparators", "median", "sigma"]).to_csv(
        os.path.join(outdir, "calibration_table.csv"), index=False)
    if len(df):
        flagged = df[df.classes != ""]
        cand = flagged[(~flagged.neighbour) & (flagged.known == "")]
        known = flagged[(flagged.known != "")]
        cand = cand.assign(evidence=[evidence(x) for x in cand.itertuples()])
        cand.to_csv(os.path.join(outdir, "candidates_raw.csv"), index=False)
        known.to_csv(os.path.join(outdir, "known_variables.csv"), index=False)
        lcdir = os.path.join(outdir, "lc"); os.makedirs(lcdir, exist_ok=True)
        byid = {s["source_id"]: s for s in stars_a}
        for sid in cand.source_id:
            s = byid[int(sid)]
            pd.DataFrame(dict(year=s["t"], mag=s["m"], mag_platecorr=s["m_c"], err=s["e"], series=s["series"],
                              plate=s["plate"])).to_csv(os.path.join(lcdir, f"{int(sid)}.csv"), index=False)
        info.update(n_analysed=len(df), n_flagged_any=len(flagged), n_candidates_raw=len(cand),
                    n_flagged_known=len(known), n_flagged_neighbour=int(flagged.neighbour.sum()),
                    class_counts=flagged.classes.str.split("|").explode().value_counts().to_dict(),
                    false_alarm_rate_all=float(len(flagged) / len(df)))
        info["known_recovery"] = known_recovery(df)
    json.dump(info, open(os.path.join(outdir, "field_summary.json"), "w"), indent=1, default=str)
    return info


def evidence(r):
    ev = []
    if "TREND" in r.classes:
        if an.TREND_METHOD == "binned":
            ev.append(f"slope {r.slope_per_century:+.2f}+-{r.slope_err_per_century:.2f} mag/century (z={r.z_slope:.1f}), span change {r.change_span:+.2f} mag, {r.sup_trend} series support")
        else:
            ev.append(f"weighted slope {r.wslope_per_century:+.2f}+-{r.wslope_err_per_century:.2f} mag/century (t={r.wslope_t:.1f}, z={r.z_wt:.1f}), "
                      f"leave-one-series-out {int(r.jk_ok)}/{int(r.jk_n)} keep t>=3")
    if "LEVEL" in r.classes: ev.append(f"1980s level - APASS = {r.level_minus_apass:+.2f} mag, colour-corrected {r.level_resid:+.2f} (z={r.z_level:.1f})")
    if "EPISODE" in r.classes: ev.append(f"{int(r.ep_len)} plates at {r.ep_amp:+.2f} mag around {r.ep_tmid:.1f}, {int(r.ep_nseries)} series, z={r.ep_z:.1f}")
    if "AMPLITUDE" in r.classes: ev.append(f"robust scatter {r.sigma_rob:.2f} mag (z={r.z_sigma:.1f}), p95-p5 {r.amp_p95_p5:.2f}, {r.sup_scatter} series")
    return "; ".join(ev)


def known_recovery(df):
    k = df[df.known != ""].copy()
    if k.empty: return {}
    k["amp"] = k.known_amp
    k["type_group"] = k.known_type.fillna("").str.upper().map(grp)
    out = {"n_known_in_sample": int(len(k)), "n_recovered_any": int((k.classes != "").sum())}
    for name, sel in [("amp>=0.5", k.amp >= 0.5), ("amp>=1.0", k.amp >= 1.0), ("amp<0.5_or_unknown", ~(k.amp >= 0.5))]:
        out[name] = [int((sel & (k.classes != "")).sum()), int(sel.sum())]
    for tgp, s in k.groupby("type_group"):
        out["type_" + tgp] = [int((s.classes != "").sum()), int(len(s))]
    return out


def grp(t):
    t = t.split("|")[0]
    if t.startswith("M") or t in ("SR", "SRA", "SRB", "SRC", "SRD", "L", "LB", "LC", "SRS", "SRPV"): return "LPV"
    if t.startswith("E") or t in ("EA", "EB", "EW", "EC", "ELL"): return "ECLIPSING"
    if t in ("CEP", "DCEP", "RR", "RRAB", "RRC", "DSCT", "CWA", "CWB", "RV", "ACEP"): return "PULSATING"
    if t in ("ROT", "BY", "RS", "SXARI"): return "ROT_SPOT"
    if t.startswith(("UG", "N", "Z", "SN", "IN", "I", "UV", "FU", "GCAS", "DPV", "BE")): return "ERUPTIVE_CV"
    return "OTHER"


if __name__ == "__main__":
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("pix", type=int); ap_.add_argument("outdir")
    ap_.add_argument("--max-stars", type=int, default=MAX_STARS_DEFAULT)
    ap_.add_argument("--cache-lc", action="store_true"); ap_.add_argument("--budget", type=float, default=None)
    a = ap_.parse_args()
    print(json.dumps(run(a.pix, a.outdir, a.max_stars, a.cache_lc, a.budget), indent=1, default=str))
