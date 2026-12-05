"""Rare-event searches (dips, giant-impact debris, steps, anomalies), adapted from dr4engine.py to the DR4 bulk columns.
Applied to ALL southern stars with >= 15 G epochs in each epoch file.  features() is dr4engine.features() minus the
built-in periodogram (the main search supplies period/power/FAP for the stars it tests) and minus the BP/RP colour test."""
import math
import numpy as np, pandas as pd

def visits(t, gap=1.0):
    """Index groups of points closer than `gap` days (Gaia field-of-view pairs and same-week revisits)."""
    if t.size == 0:
        return []
    return np.split(np.arange(t.size), np.where(np.diff(t) > gap)[0] + 1)


def _nearest(sorted_t, x):
    """Index of the nearest element of sorted_t for every x."""
    o = np.argsort(sorted_t); st = sorted_t[o]
    j = np.searchsorted(st, x).clip(1, st.size - 1)
    j = np.where(np.abs(st[j - 1] - x) <= np.abs(st[j] - x), j - 1, j)
    return o[j]


def features(lc):
    t, m, e = lc["G"]
    o = np.argsort(t); t, m, e = t[o], m[o], e[o]
    n = t.size; med = np.median(m); mad = 1.4826 * np.median(np.abs(m - med))
    jit = max(mad, float(np.median(e)))
    z = (m - med) / np.sqrt(e ** 2 + 0.25 * jit ** 2 + 1e-8)
    q5, q25, q75, q95 = np.percentile(m, [5, 25, 75, 95])
    f = dict(n=n, span=float(t[-1] - t[0]), med_mag=float(med), mad=float(mad), med_err=float(np.median(e)),
             iqr_over_err=float((q75 - q25) / np.median(e)), amp90=float(q95 - q5),
             chi2red=float(np.sum(((m - np.average(m, weights=1 / e ** 2)) / e) ** 2) / max(n - 1, 1)),
             skew=float(pd.Series(m).skew()), kurt=float(pd.Series(m).kurt()),
             vonneumann=float(np.sum(np.diff(m) ** 2) / max(np.sum((m - m.mean()) ** 2), 1e-12)))
    # trend
    if f["span"] > 30:
        A = np.vstack([np.ones(n), (t - t.mean()) / 365.25]).T
        w = 1 / np.sqrt(e ** 2 + mad ** 2 + 1e-6)
        b, res, *_ = np.linalg.lstsq(A * w[:, None], m * w, rcond=None)
        cov = np.linalg.pinv((A * w[:, None]).T @ (A * w[:, None])); f["trend"] = float(b[1]); f["trend_sig"] = float(b[1] / math.sqrt(max(cov[1, 1], 1e-12)))
    else:
        f["trend"] = f["trend_sig"] = 0.0
    f.update(period=np.nan, ls_power=0.0, log_fap=0.0)   # filled from the main periodogram when the star was tested
    # dimming and brightening episodes
    for sign, tag in ((1, "dip"), (-1, "bri")):
        sel = sign * z > 5
        f[f"{tag}_n"] = int(sel.sum()); f[f"{tag}_depth"] = float(sign * (m[sel] - med).max()) if sel.any() else 0.0
        best = (0, 0.0, 0.0, 0, 0.0)            # points, duration, depth, visits, centre
        if sel.sum() >= 2:
            idx = np.where(sel)[0]
            # an episode: consecutive faint points not separated by a normal point
            groups = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
            for g in groups:
                nv = len(visits(t[g]))
                cand = (g.size, float(t[g[-1]] - t[g[0]]), float(sign * (m[g] - med).max()), nv, float(t[g].mean()))
                if (cand[0], cand[3]) > (best[0], best[3]):
                    best = cand
        f[f"{tag}_ep_n"], f[f"{tag}_ep_dur"], f[f"{tag}_ep_depth"], f[f"{tag}_ep_visits"], f[f"{tag}_ep_t"] = best
        f[f"{tag}_frac"] = float(sel.mean())
    # evidence that a dimming lasted: consecutive faint observations >= 1 d (and <= 200 d) apart with nothing normal in between, and how
    # many normal observations sit within 3 d of the faint ones (eclipsing binaries: many; long dimmings: few)
    fz = z > 5
    pairs = fz[:-1] & fz[1:]; dts = np.diff(t)[pairs]
    f["dip_proven_days"] = float(dts[dts <= 200].max()) if (dts <= 200).any() else 0.0
    if fz.any():
        near = np.abs(t[None, :] - t[fz][:, None]) < 3
        nn = int((near & ~fz[None, :]).sum()); fn = int((near & fz[None, :]).sum() - fz.sum())
        f["dip_near_normal_frac"] = nn / max(nn + fn, 1)
    else:
        f["dip_near_normal_frac"] = 1.0
    # largest step: one split in time with both sides flat (the start or the end of a dimming that lasts longer than the
    # baseline, e.g. Gaia17bpp's 7-year eclipse ending in 2018, or a debris cloud arriving)
    f.update(step=0.0, step_sig=0.0, step_t=np.nan, step_flat=np.inf)
    if n >= 12:
        cs, cs2 = np.cumsum(m), np.cumsum(m ** 2)
        k = np.arange(5, n - 5)
        if k.size:
            mu1 = cs[k - 1] / k; mu2 = (cs[-1] - cs[k - 1]) / (n - k)
            v1 = cs2[k - 1] / k - mu1 ** 2; v2 = (cs2[-1] - cs2[k - 1]) / (n - k) - mu2 ** 2
            sd = np.sqrt(np.clip(v1, 0, None) / k + np.clip(v2, 0, None) / (n - k) + np.median(e) ** 2 * (1 / k + 1 / (n - k)))
            sig = np.abs(mu2 - mu1) / sd; j = int(np.argmax(sig))
            f.update(step=float(mu2[j] - mu1[j]), step_sig=float(sig[j]), step_t=float(t[k[j]]),
                     step_flat=float(np.sqrt(max(v1[j], v2[j], 0))))
    # scatter outside the strongest dimming episode
    sel = z > 5
    f["quiet_mad"] = float(1.4826 * np.median(np.abs(m[~sel] - np.median(m[~sel])))) if (~sel).sum() > 5 else float(mad)
    f["dip_dcolour"] = np.nan
    return f



def main_sequence_like(F):
    """Exclude giants and very red stars (long-period variables) from the giant-impact list: Gaia absolute G > 2 when
    the parallax is good, otherwise BP-RP < 2.5."""
    good = (F.parallax / F.parallax_error) > 5
    mg = F.phot_g_mean_mag + 5 * np.log10(F.parallax.clip(lower=1e-3) / 100)
    return F[(good & (mg > 2)) | (~good & (F.bp_rp < 2.5))]



NOT_STELLAR = {"AGN", "GALAXY", "QSO"}


def stellar(F):
    """Keep stars: significant parallax or proper motion, and not classed extragalactic by Gaia.
    Quasars and galaxies vary stochastically and would otherwise fill the rare-event lists."""
    plx = F.parallax / F.parallax_error
    pm = np.hypot(F.pmra.fillna(0), F.pmdec.fillna(0))
    return F[((plx >= 3) | (pm >= 5)) & ~F.gaia_class.fillna("").str.upper().isin(NOT_STELLAR)]


def _rank(c):
    """Unflagged (unknown) stars first, then by score."""
    c["known_variable"] = c.flagged_variable.fillna(False) | (c.possible_variable.fillna(False) if "possible_variable" in c else False)
    return c.sort_values(["known_variable", "score"], ascending=[True, False])


def search_dips(F):
    """Single long deep dimming episode on an otherwise quiet star. With sparse Gaia sampling a periodogram aliases a
    long dip into a short period, so periodicity is not used here; eclipsing-binary impostors are reduced by requiring
    no normal points near the faint ones and are removed by the ZTF check in followup.py."""
    F = main_sequence_like(stellar(F))
    c = F[(F.dip_proven_days >= 1) & (F.dip_near_normal_frac < 0.5) & (F.dip_ep_n >= 3) & (F.dip_ep_visits >= 2) & (F.dip_ep_depth >= 0.10) &
          (F.quiet_mad < np.maximum(0.04, F.dip_ep_depth / 4)) & (F.bri_n <= 1) &
          (F.dip_frac < 0.6)].copy()
    c["score"] = c.dip_ep_depth * np.sqrt(c.dip_ep_n) / np.maximum(c.quiet_mad, 0.005)
    return _rank(c)


def search_impact(F):
    """Long irregular dimming lasting >= 30 d with many faint points on a star quiet outside it.
    Main contaminants (YSO dippers, R CrB stars, long-period variables) are labelled, not hidden."""
    F = main_sequence_like(stellar(F))
    c = F[(F.dip_proven_days >= 1) & (F.dip_near_normal_frac < 0.5) & (F.dip_ep_n >= 5) & (F.dip_ep_visits >= 3) & (F.dip_ep_depth >= 0.2) & (F.dip_ep_dur >= 30) & (F.quiet_mad < 0.05)].copy()
    c["score"] = c.dip_depth * np.sqrt(c.dip_n) * np.log10(c.dip_ep_dur.clip(lower=1))
    return _rank(c)


def search_step(F):
    """A large lasting change of brightness, flat on both sides: one edge of a dimming longer than the baseline."""
    F = stellar(F)
    c = F[(F.step.abs() >= 0.3) & (F.step_sig >= 15) & (F.step_flat < np.maximum(0.05, F.step.abs() / 5))].copy()
    c["score"] = c.step.abs() * np.log10(c.step_sig)
    return _rank(c)


ANOMALY_FEATURES = ["iqr_over_err", "amp90", "chi2red", "skew", "kurt", "vonneumann", "trend", "ls_power", "log_fap",
                    "dip_frac", "bri_frac", "dip_ep_dur", "bri_ep_dur", "dip_depth", "bri_depth", "quiet_mad", "step", "step_sig"]


def search_anomaly(F, top=10):
    from sklearn.ensemble import IsolationForest
    X = F[ANOMALY_FEATURES].replace([np.inf, -np.inf], np.nan).fillna(0).values
    if len(X) < 200:
        return F.iloc[:0].assign(score=[])
    X = np.sign(X) * np.log1p(np.abs(X))
    s = -IsolationForest(n_estimators=200, random_state=0).fit(X).score_samples(X)
    c = F.assign(score=s).sort_values("score", ascending=False)
    return c[(c.chi2red > 3) | (c.iqr_over_err > 2)].head(top)


