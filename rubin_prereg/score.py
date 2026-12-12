"""score.py - frozen scoring of the Rubin alert-completeness pre-registration.

Inputs: PKG (predictions_stars.csv, predictions_events.csv, controls.csv, control_windows.csv) and CACHE, written
by fetch_alerts.py after the window closes:
  star_sources.csv     star_id, object_id, ra, dec, mjd_tai, band, flux, flux_err  (DiaSources near each star)
  neighbour_epochs.csv star_id, object_id, mjd_tai                                  (other objects near each star)
  fetch_log.json       {"ok": [star_id, ...], "failed": {...}}                      (stars the fetcher reached)
Rules (FROZEN.md): association 1" after proper motion and |flux|/err >= 5; a window is observed when >= 2 other
objects have DiaSources or forced sources within 30 s of one another inside it; an event is caught when an
associated DiaSource with the expected sign of difference flux lies inside it.
Usage: python score.py PKG CACHE OUT
"""
import json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core as C

BINS = {"median_r": [16.5, 17.5, 18.5, 19.5, 20.501],
        "abs_dm_r": [0.1, 0.2, 0.4, 0.8, np.inf],
        "duration_d": [0.0, 1 / 24, 3 / 24, 0.5, 2.0, np.inf],
        "abs_gal_b": [10, 20, 30, 50, 90],
        "abs_ecl_lat": [0, 10, 20, 40, 90],
        "dec": [-25, -15, -5, 5]}
VISIT_DM_BINS = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8, np.inf]


def frac(k, n):
    p, lo, hi = C.wilson(int(k), int(n))
    return dict(k=int(k), n=int(n), frac=p, lo95=lo, hi95=hi)


def star_tables(stars, src, nb):
    """dict star_id -> (associated DiaSources, neutral visit times)."""
    out = {}
    sg = dict(tuple(src.groupby("star_id"))) if len(src) else {}
    ng = dict(tuple(nb.groupby("star_id"))) if len(nb) else {}
    for r in stars.itertuples():
        s = sg.get(r.star_id, src.iloc[:0])
        star = dict(ra=r.ra, dec=r.dec, pmra=r.pmra, pmdec=r.pmdec,
                    ref_epoch=r.ref_epoch if np.isfinite(r.ref_epoch) else 2017.5)
        a = s[C.associated(star, s)] if len(s) else s
        own = set(a["object_id"]) if len(a) else set()
        n = ng.get(r.star_id, nb.iloc[:0])
        n = n[~n["object_id"].isin(own)]
        out[r.star_id] = (a, C.visit_times(n))
    return out


def model_ref(coef):
    _, y = C.phase_curve(np.asarray(coef, float), 1000)
    return float(np.median(y))


def main(pkg, cache, out):
    os.makedirs(out, exist_ok=True)
    st = pd.read_csv(os.path.join(pkg, "predictions_stars.csv"))
    ev = pd.read_csv(os.path.join(pkg, "predictions_events.csv"))
    ct = pd.read_csv(os.path.join(pkg, "controls.csv"))
    cw = pd.read_csv(os.path.join(pkg, "control_windows.csv"))
    src = pd.read_csv(os.path.join(cache, "star_sources.csv"))
    nb = pd.read_csv(os.path.join(cache, "neighbour_epochs.csv"))
    w0, w1 = C.W0_MJD_UTC + C.TAI_MINUS_UTC_D, C.W1_MJD_UTC + C.TAI_MINUS_UTC_D
    tab = star_tables(pd.concat([st, ct], ignore_index=True), src, nb)
    flog = os.path.join(cache, "fetch_log.json")         # stars the fetcher reached; a reached star with no rows
    if os.path.exists(flog):                              # counts as fetched (nothing near it), a failed one does not
        covered = set(json.load(open(flog))["ok"])
    else:
        covered = set(src.star_id) | set(nb.star_id)
    # ---- events
    rows = []
    for e in ev.itertuples():
        a, v = tab[e.star_id]
        obs, caught = C.score_event(e._asdict(), a, v)
        nv = int(np.sum((v >= e.t_lo_tai) & (v <= e.t_hi_tai)))
        rows.append(dict(event_id=e.event_id, observed=obs, caught=caught, n_visits=nv, fetched=e.star_id in covered))
    sc = ev.merge(pd.DataFrame(rows), on="event_id")
    sc["abs_dm_r"], sc["abs_gal_b"], sc["abs_ecl_lat"] = sc.dm_r.abs(), sc.gal_b.abs(), sc.ecl_lat.abs()
    sc.to_csv(os.path.join(out, "per_event.csv"), index=False)
    q = sc[sc.qualified & sc.fetched]
    qo = q[q.observed]
    res = dict(n_qualified_events=int(len(sc[sc.qualified])), n_scored=int(len(q)),
               C_stream=frac(q.caught.sum(), len(q)), C_observed=frac(qo.caught.sum(), len(qo)),
               fraction_observed=frac(q.observed.sum(), len(q)), by_class={}, splits={})
    qn = qo[qo.cls != "LPV"]                    # primary: LPV signs depend on the unknown template phase
    res["C_observed_excl_LPV"] = frac(qn.caught.sum(), len(qn))
    for k, g in q.groupby("cls"):
        go = g[g.observed]
        res["by_class"][k] = dict(C_stream=frac(g.caught.sum(), len(g)), C_observed=frac(go.caught.sum(), len(go)))
    for name, edges in BINS.items():
        cut = pd.cut(qo[name], edges, right=False)
        res["splits"][name] = {str(iv): frac(g.caught.sum(), len(g)) for iv, g in qo.groupby(cut, observed=False)}
    # ---- per-visit efficiency against the predicted |delta m| at each visit (r-band model)
    sti = st.set_index("star_id")
    pv = []
    for e in qo.itertuples():
        a, v = tab[e.star_id]
        vv = v[(v >= e.t_lo_tai) & (v <= e.t_hi_tai)]
        if len(vv) == 0:
            continue
        s = sti.loc[e.star_id]
        coef = json.loads(s.coef_r)
        dm = C.predict_mag(coef, s.P, s.tref_hmjd, vv, s.ra, s.dec) - model_ref(coef)
        at = a["mjd_tai"].to_numpy() if len(a) else np.array([])
        sg = np.sign(a["flux"].to_numpy()) if len(a) else np.array([])
        for t, d in zip(vv, dm):
            hit = np.abs(at - t) <= C.VISIT_DT_S / 86400.0
            pv.append(dict(event_id=e.event_id, star_id=e.star_id, mjd_tai=t, dm_pred=float(d),
                           detected=bool(hit.any()), detected_right_sign=bool((hit & (sg == e.expected_sign)).any())))
    pv = pd.DataFrame(pv)
    pv.to_csv(os.path.join(out, "per_visit.csv"), index=False)
    if len(pv):
        cut = pd.cut(pv.dm_pred.abs(), VISIT_DM_BINS, right=False)
        res["per_visit_efficiency"] = {str(iv): frac(g.detected_right_sign.sum(), len(g))
                                       for iv, g in pv.groupby(cut, observed=False)}
    # ---- controls: per-visit false-alert rate and chance catches in transplanted windows
    nv_tot = nv_hit = 0
    for r in ct.itertuples():
        if r.star_id not in covered:
            continue
        a, v = tab[r.star_id]
        vv = v[(v >= w0) & (v <= w1)]
        at = a["mjd_tai"].to_numpy() if len(a) else np.array([])
        nv_tot += len(vv)
        nv_hit += int(sum(np.any(np.abs(at - t) <= C.VISIT_DT_S / 86400.0) for t in vv))
    res["control_per_visit_false_alert"] = frac(nv_hit, nv_tot)
    cr = []
    for w in cw.itertuples():
        if w.star_id not in covered:
            continue
        a, v = tab[w.star_id]
        o, c = C.score_event(dict(t_lo_tai=w.t_lo_tai, t_hi_tai=w.t_hi_tai, expected_sign=w.expected_sign), a, v)
        cr.append((o, c))
    cr = np.array(cr, bool).reshape(-1, 2)
    obs = cr[cr[:, 0]] if len(cr) else cr
    res["control_chance_catch_observed"] = frac(obs[:, 1].sum() if len(obs) else 0, len(obs))
    res["excess_C_observed_minus_chance"] = (res["C_observed"]["frac"] - res["control_chance_catch_observed"]["frac"])
    res["stars_not_fetched"] = int(len(set(st.star_id) | set(ct.star_id)) - len(covered & (set(st.star_id) | set(ct.star_id))))
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=float)
    print(json.dumps({k: res[k] for k in ("C_stream", "C_observed", "fraction_observed",
                                          "control_per_visit_false_alert", "control_chance_catch_observed")}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
