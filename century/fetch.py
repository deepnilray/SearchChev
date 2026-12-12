"""Download DASCH DR7 light curves for each target and its comparison ensemble (GitHub Actions only).
For a target: Gaia DR3 stars within 1 deg (2 deg if sparse) within 1 mag in G and 0.3 in BP-RP, RUWE < 1.4, not flagged
VARIABLE, ranked by closeness in (G, BP-RP, position). Up to ENS_MAX usable members (>= MIN_POINTS frozen-clean points);
the first N_TWINS members within 0.5 mag and 0.2 in colour are the target's twins.
Usage: python fetch.py TARGETS.csv SHARD NSHARD OUT.pkl.gz MINUTES"""
import sys, time, gzip, pickle, argparse
import numpy as np
import pandas as pd
from common import an, Client, ConeTooBig, tap, b_from_gaia, yr

ENS_MAX = 20
N_TWINS = 10
MAX_TRIES = 40
MIN_POINTS = 60          # frozen-clean points for a usable comparison star (= dasch MIN_CLEAN)
DG_ENS, DC_ENS = 1.0, 0.3
DG_TWIN, DC_TWIN = 0.5, 0.2
MATCH_ARCSEC = 4.0
B_TOL = 1.2


def gaia_cone(ra, dec, rdeg, glo, ghi):
    q = (f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag FROM gaiadr3.gaia_source "
         f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{rdeg})) "
         f"AND phot_g_mean_mag BETWEEN {glo:.3f} AND {ghi:.3f}")
    d = tap(q)
    d["pmra"] = d.pmra.fillna(0.0); d["pmdec"] = d.pmdec.fillna(0.0)
    return d


def sep_deg(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def to_j2000(row):
    dt = -16.0   # Gaia DR3 epoch 2016.0 -> 2000.0
    dec = row.dec + row.pmdec * dt / 3.6e6
    ra = row.ra + row.pmra * dt / 3.6e6 / max(np.cos(np.radians(row.dec)), 1e-3)
    return ra % 360, dec


def minimal_clean(lc):
    """All detections usable for the raw (literature-style) analysis + boolean of the frozen dasch cuts."""
    m = lc["magcal_magdep"]; e = lc["magcal_magdep_rms"]; lim = lc["limiting_mag_local"]
    det = ~((lc["gsc_bin_index"] == 0) & (lc["sextractor_number"] == 0)) & np.isfinite(m)
    t = yr(lc["date_jd"])
    ok = det & (m > 3) & (m < 22) & (t > 1875) & (t < 1995)
    ok &= np.nan_to_num(lc["reject_flag"], nan=0) == 0
    ok &= np.array([an.series_ok(s) for s in lc["series"]], bool) if len(m) else ok
    ok &= np.nan_to_num(e, nan=9) <= 0.33                     # Hippke et al. 2016 sec. 2.2 (b)
    ok &= m < lim - 0.2                                       # Hippke et al. 2016 sec. 2.2 (c)
    af = np.nan_to_num(lc["aflags"], nan=0).astype(np.int64)
    bf = np.nan_to_num(lc["bflags"], nan=0).astype(np.int64)
    frozen = ((af & an.AFLAG_BAD) == 0) & ((bf & an.BFLAG_BAD) == 0) & (m < lim - an.LIMMAG_MARGIN) \
        & ~(np.nan_to_num(lc["ellipticity"], nan=0) > an.MAX_ELLIPT)
    idx = np.where(ok)[0]
    idx = idx[np.argsort(~frozen[idx], kind="stable")]       # on duplicate plates keep a frozen-clean detection first
    plate = np.array([f"{s}{int(p)}.{int(a)}.{int(b)}" for s, p, a, b in
                      zip(lc["series"][idx], lc["plate_number"][idx], lc["mosaic_number"][idx], lc["solution_number"][idx])])
    _, first = np.unique(plate, return_index=True)            # one detection per plate exposure
    first = np.sort(first); idx = idx[first]; plate = plate[first]
    o = np.argsort(t[idx], kind="stable"); idx = idx[o]; plate = plate[o]
    return dict(t=t[idx], m=m[idx].astype(np.float32), e=np.nan_to_num(e[idx], nan=0.15).astype(np.float32),
                series=lc["series"][idx].astype("U8"), plate=plate, cdist=lc["plate_center_dist_deg"][idx].astype(np.float32),
                lim=lim[idx].astype(np.float32), frozen=frozen[idx], aflag0=(af[idx] == 0))


def dasch_star(c, row):
    """APASS/DASCH match for one Gaia row and its cleaned light curve; None if unmatched or ambiguous."""
    ra, dec = to_j2000(row)
    try:
        rows = c.querycat(ra, dec, 10.0)
    except ConeTooBig:
        return None, "cone"
    cand = []
    for r in rows:
        try:
            s = sep_deg(ra, dec, float(r["ra_deg"]), float(r["dec_deg"])) * 3600
        except (KeyError, ValueError):
            continue
        if s <= MATCH_ARCSEC: cand.append((s, r))
    if not cand: return None, "no_apass"
    if len(cand) > 1: return None, "ambiguous"
    r = cand[0][1]
    try:
        std = float(r.get("stdmag", "nan"))
    except ValueError:
        std = np.nan
    if np.isfinite(row.bp_rp) and 0 < std < 30 and abs(std - b_from_gaia(row.phot_g_mean_mag, row.bp_rp)) > B_TOL:
        return None, "mag_mismatch"
    lc = c.lightcurve(int(r["gsc_bin_index"]), int(r["ref_number"]))
    cl = minimal_clean(lc)
    meta = dict(source_id=int(row.source_id), ra=float(row.ra), dec=float(row.dec), G=float(row.phot_g_mean_mag),
                bp_rp=float(row.bp_rp) if np.isfinite(row.bp_rp) else np.nan, ruwe=float(row.ruwe) if np.isfinite(row.ruwe) else np.nan,
                apass_b=std, gsc_bin_index=int(r["gsc_bin_index"]), ref_number=int(r["ref_number"]), n_raw=int(len(lc["date_jd"])))
    return dict(meta=meta, **cl), "ok"


def field_for(c, tgt, cache, stats):
    hint, half = (tgt.mag, 1.5) if np.isfinite(tgt.mag) else (10.5, 2.5)
    for rdeg in (0.5, 1.0, 2.0):   # dense fields (Kepler) answer at 0.5 deg; big cones time out there
        g = gaia_cone(tgt.ra, tgt.dec, rdeg, hint - half, hint + half)
        if g.empty: continue
        d = sep_deg(tgt.ra, tgt.dec, g.ra.values, g.dec.values)
        near = g[d * 3600 < 5.0]
        if near.empty: return None, "no_gaia_target"
        trow = near.sort_values("phot_g_mean_mag").iloc[0]
        g = g.assign(sep=d)
        ens = g[(g.source_id != trow.source_id) & (np.abs(g.phot_g_mean_mag - trow.phot_g_mean_mag) <= DG_ENS)
                & (np.abs(g.bp_rp - trow.bp_rp) <= DC_ENS) & (g.ruwe < 1.4) & (g.phot_variable_flag != "VARIABLE")
                & (g.sep * 3600 > 30)]
        if len(ens) >= 40 or rdeg == 2.0: break
    else:
        return None, "no_gaia"
    rank = ((ens.phot_g_mean_mag - trow.phot_g_mean_mag) / DG_TWIN) ** 2 + ((ens.bp_rp - trow.bp_rp) / DC_TWIN) ** 2 + (ens.sep / 1.0) ** 2
    ens = ens.assign(rank=rank.values).sort_values("rank")
    tid = int(trow.source_id)
    if tid not in cache:
        cache[tid] = dasch_star(c, trow)[0]
    if cache[tid] is None: return None, "target_not_in_dasch"
    members, twins, tries = [], [], 0
    for _, r in ens.iterrows():
        if len(members) >= ENS_MAX or tries >= MAX_TRIES: break
        sid = int(r.source_id)
        if sid not in cache:
            tries += 1
            try:
                st, why = dasch_star(c, r)
            except Exception as e:                            # one failing member must not lose the field
                st, why = None, "member_error:" + type(e).__name__
            stats[why] = stats.get(why, 0) + 1
            cache[sid] = st
        st = cache[sid]
        if st is None or int(st["frozen"].sum()) < MIN_POINTS: continue
        members.append(sid)
        if abs(r.phot_g_mean_mag - trow.phot_g_mean_mag) <= DG_TWIN and abs(r.bp_rp - trow.bp_rp) <= DC_TWIN and len(twins) < N_TWINS:
            twins.append(sid)
    return dict(name=tgt["name"], sample=tgt["sample"], target=tid, members=members, twins=twins, radius_deg=rdeg), "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("targets"); ap.add_argument("shard", type=int); ap.add_argument("nshard", type=int)
    ap.add_argument("out"); ap.add_argument("minutes", type=float)
    a = ap.parse_args()
    t_end = time.time() + a.minutes * 60
    T = pd.read_csv(a.targets)
    T = T[T["shard"] == a.shard] if "shard" in T else T.iloc[a.shard::a.nshard]
    c = Client(min_interval=0.15)
    cache, fields, fails, stats = {}, [], {}, {}
    def save(done):
        stars = {k: v for k, v in cache.items() if v is not None}
        with gzip.open(a.out, "wb") as f:
            pickle.dump(dict(stars=stars, fields=fields, fails=fails, stats=stats, done=done, n_targets=len(T),
                             api_calls=c.n_calls, api_retries=c.n_retries), f, protocol=5)
    for i, (_, tgt) in enumerate(T.iterrows()):
        if time.time() > t_end: print("deadline reached after", i, "targets", flush=True); save(False); return
        try:
            fld, why = field_for(c, tgt, cache, stats)
        except Exception as e:
            fld, why = None, "error:" + repr(e)[:150]
        if fld is None: fails[tgt["name"]] = why
        else: fields.append(fld)
        if i % 10 == 0:
            print(f"{i}/{len(T)} {tgt['name']} {why} members={len(fld['members']) if fld else 0} stars={len(cache)} "
                  f"calls={c.n_calls} retries={c.n_retries}", flush=True)
        if i % 50 == 49: save(False)
    save(True)
    print("done", len(fields), "fields", len(fails), "fails", stats, flush=True)


if __name__ == "__main__":
    main()
