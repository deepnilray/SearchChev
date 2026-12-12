"""merge.py - join the build shards into the frozen pre-registration package (no Rubin alert data used).

Writes to OUT: predictions_stars.csv, predictions_events.csv, controls.csv, control_windows.csv,
backtest.csv, calibration.json, build_summary.json.
Usage: python merge.py SHARD_DIR OUT
"""
import glob, json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core as C

SEED = 20261212
P_AGREE, THETA_MAX = 1e-3, 0.25        # eligibility (set after the ZTF back-test, before any alert was read)


def cat(d, kind):
    fs = sorted(glob.glob(os.path.join(d, f"{kind}_shard*.csv")))
    parts = [pd.read_csv(f) for f in fs if os.path.getsize(f) > 2]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def known_recovery(st):
    """Known-object check: SearchChev stars whose fitted period matches the catalogue period (or x2, /2) to 0.1 %."""
    k = st[st.searchchev & st.P_catalogue.notna()] if "P_catalogue" in st else st.iloc[:0]
    if k.empty:
        return dict(n=0)
    r = k.P / k.P_catalogue
    same = (np.abs(r - 1) < 1e-3)
    alias = (np.abs(r - 2) < 2e-3) | (np.abs(r - 0.5) < 5e-4)
    return dict(n=int(len(k)), same=int(same.sum()), double_or_half=int(alias.sum()),
                other=int((~same & ~alias).sum()))


def galactic_ecliptic(ra, dec):
    from astropy.coordinates import SkyCoord, GeocentricTrueEcliptic
    import astropy.units as u
    c = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg)
    return c.galactic.b.deg, c.transform_to(GeocentricTrueEcliptic()).lat.deg


def main(src, out):
    os.makedirs(out, exist_ok=True)
    st, ev, bt, ct = (cat(src, k) for k in ("stars", "events", "backtest", "controls"))
    if st.empty:
        raise SystemExit("no variable stars were built; nothing to merge")
    if ct.empty:
        ct = pd.DataFrame(columns=["star_id", "ra", "dec", "tile", "median_r"])
    st = st.drop_duplicates("star_id").sort_values("star_id")
    ct = ct[~ct.star_id.isin(st.star_id)].drop_duplicates("star_id").sort_values("star_id")
    # eligible (predictable) star: it has a back-test, the period fitted on the early data alone agrees with the
    # full-data period to 0.1 % (no alias switch), and the fold is clean (PDM theta <= THETA_MAX). Only eligible
    # stars calibrate the timing and only their events can qualify; the others stay listed with eligible = False.
    if len(bt):
        pe = bt[["star_id", "P"]].rename(columns={"P": "P_early"})
        st = st.drop(columns=["P_early"], errors="ignore").merge(pe, on="star_id", how="left")
    else:
        st["P_early"] = np.nan
    st["eligible"] = ((np.abs(st.P_early / st.P - 1) <= P_AGREE) & (st.theta <= THETA_MAX)).fillna(False).astype(bool)
    bt = bt[bt.star_id.isin(st.star_id[st.eligible])] if len(bt) else bt
    # per-class calibration from the eligible back-tests; classes with < 20 take the largest factor measured
    cal = {k: C.calibration_factor(g.z) for k, g in bt.groupby("cls")} if len(bt) else {}
    measured = [v for v in cal.values() if np.isfinite(v)]
    fallback = max(measured) if measured else 3.0
    calib = {k: (cal.get(k) if np.isfinite(cal.get(k, np.nan)) else fallback) for k in ("ECL", "RR", "LPV", "PER")}
    cov = {k: dict(n=int(len(g)), frac_abs_z_lt_1=float(np.mean(np.abs(g.z) < 1)),
                   frac_abs_z_lt_2=float(np.mean(np.abs(g.z) < 2)), median_abs_z=float(np.median(np.abs(g.z))))
           for k, g in bt.groupby("cls")} if len(bt) else {}
    ev = C.finalize_events(ev, calib).sort_values(["star_id", "t_center_tai"])
    ev["qualified"] = ev["qualified"] & ev.star_id.isin(st.star_id[st.eligible])
    ev.insert(0, "event_id", [f"E{i:06d}" for i in range(len(ev))])
    b, beta = galactic_ecliptic(st.ra, st.dec)
    st["gal_b"], st["ecl_lat"] = b, beta
    if len(ct):
        b, beta = galactic_ecliptic(ct.ra, ct.dec)
        ct["gal_b"], ct["ecl_lat"] = b, beta
    ev = ev.merge(st[["star_id", "gal_b", "ecl_lat", "dec"]], on="star_id", how="left")
    # pair each control with a variable star of the nearest median r in the same tile (else anywhere),
    # seeded; its qualified event windows are transplanted to the control for the chance-catch rate
    rng = np.random.default_rng(SEED)
    qstars = st[st.star_id.isin(ev[ev.qualified].star_id)]
    pair = []
    for r in ct.itertuples():
        pool = qstars[qstars.tile == r.tile]
        if pool.empty:
            pool = qstars
        if pool.empty:
            pair.append(""); continue
        d = np.abs(pool.median_r.to_numpy() - r.median_r)
        best = np.flatnonzero(d <= d.min() + 1e-9)
        pair.append(pool.star_id.iat[int(rng.choice(best))])
    ct["paired_star_id"] = pair
    cw = ct[["star_id", "paired_star_id"]].merge(
        ev[ev.qualified][["star_id", "event_id", "t_lo_tai", "t_hi_tai", "expected_sign", "duration_d", "dm_r"]]
        .rename(columns={"star_id": "paired_star_id"}), on="paired_star_id")
    st.to_csv(os.path.join(out, "predictions_stars.csv"), index=False)
    ev.to_csv(os.path.join(out, "predictions_events.csv"), index=False)
    ct.to_csv(os.path.join(out, "controls.csv"), index=False)
    cw.to_csv(os.path.join(out, "control_windows.csv"), index=False)
    bt.to_csv(os.path.join(out, "backtest.csv"), index=False)
    json.dump(dict(calibration_factor=calib, measured=cal, backtest_coverage=cov), open(os.path.join(out, "calibration.json"), "w"), indent=1)
    logs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(src, "log_shard*.json")))]
    summ = dict(stars=int(len(st)), stars_by_class=st.cls.value_counts().to_dict(),
                eligible_stars=int(st.eligible.sum()), eligible_by_class=st[st.eligible].cls.value_counts().to_dict(),
                searchchev_stars=int(st.searchchev.sum()) if len(st) else 0,
                searchchev_period_recovered=known_recovery(st),
                events=int(len(ev)), qualified_events=int(ev.qualified.sum()),
                qualified_by_class=ev[ev.qualified].cls.value_counts().to_dict(),
                stars_with_qualified_event=int(ev[ev.qualified].star_id.nunique()),
                controls=int(len(ct)), control_windows=int(len(cw)),
                tiles_done=sum(len(l["tiles_done"]) for l in logs),
                tiles_failed={k: v for l in logs for k, v in l["tiles_failed"].items()},
                footprint_used=[l["footprint_used"] for l in logs],
                tiles_selected=logs[0]["tiles_selected"] if logs else [])
    json.dump(summ, open(os.path.join(out, "build_summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
