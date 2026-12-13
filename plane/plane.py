"""Channel 2 of the exhaustive search: the sky the DR4 real-sky search skipped (EXHAUSTIVE.md, plane brief of 13 Dec 2026).

Regions, in order: (1) the Galactic plane |b| < 15 deg in ZTF's footprint (dec >= -25), G 13-18.5; (2) the faint end
G 18.5-20.5 at |b| >= 15; (3) stars with neighbours that channel 1's isolation cut removed. This file holds the pilot
for region 1 (20 plane partitions) and the pieces every region shares.

Detector: channel 1's frozen one, unchanged (realsky.ch1_stage, results/realsky1/model, lunar deviation 2). Deviations
from channel 1, each listed in plane/FROZEN.md:
  D1  targets are not required to be isolated; the isolation cut is replaced by the contamination test below.
  D2  ZTF light curves are assigned to the Gaia DR4 source (any G < 21) that dominates the ZTF PSF at the ZTF position
      (largest predicted r flux x PSF weight within MATCH_ARCSEC), not to the nearest G 13-18.5 star.
  D3  region 1 tiles are HATS partitions of any order with |b| < 15 (channel 1 used order 5 at |b| >= 15).

Contamination test (replaces the isolation cut; run on every detector hit, including injections and known stars):
  - every Gaia DR4 source within RAD_ARCSEC of the target is listed;
  - each neighbour's flux share in ZTF r and g at the target position is predicted from G and BP-RP (Gaia DR2-to-PS1
    colour transformation, Evans et al. 2018, about 0.1 mag), times a Gaussian PSF of FWHM_ARCSEC (2.5", wider than
    ZTF's median 2.0", so neighbours are given more light, not less);
  - a neighbour CAN EXPLAIN the signal when its r share f >= EXPLAIN_FRAC x (1 - 10^(-0.4 A)), A the target's 5-95%
    magnitude range: varying by 100% of its own flux it could make the observed change;
  - each neighbour that can explain is tested: (a) its own Gaia DR4 epoch G light curve: the candidate period (or half,
    double) significant there -> REJECT "BLEND_DR4"; (b) its own ZTF r light curve, if it owns one: the candidate period
    significant there with a larger flux amplitude than the target's -> REJECT "BLEND_ZTF";
  - a neighbour that can explain and was not cleared by either test -> "CONTAM_POSSIBLE" (not clean); a failed
    epoch-photometry lookup -> "CONTAM_UNVERIFIED" (not clean, never NEW);
  - "CLEAN" only when every neighbour that can explain was cleared by at least one of its light curves.
Only CLEAN hits count as detections in every pilot number (false alarms, injections, known stars).
"""
import os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
for p in (ROOT, os.path.join(ROOT, "exhaustive")):
    if p not in sys.path:
        sys.path.insert(0, p)

VERSION = 1
MATCH_ARCSEC = 1.5          # ZTF object to Gaia source
RAD_ARCSEC = 5.0            # neighbours listed by the contamination test
FWHM_ARCSEC = 2.5           # PSF used for flux shares (ZTF median about 2.0")
EXPLAIN_FRAC = 0.9          # 10% allowance for the colour transformation
G_TARGET = (13.0, 18.5)     # region 1 and 3; region 2 is 18.5-20.5
G_FIELD_MAX = 21.0          # every DR4 source down to this G is a possible contaminant
PERIOD_TOL = 0.01
DETECT_SIGMA = 5.0          # a light curve "could show" an amplitude this many sigma above its fit error
EDGE_ARCSEC = 7.0           # stars nearer the partition edge are left out (their neighbours may lie outside)
LS_FAP_MAX = 1e-3           # a period is "significant" in a neighbour's light curve below this false-alarm probability
PILOT_SEED = 20261215
N_PILOT = 20
ROWS_RANGE = (5e4, 4e5)     # pilot partitions of a size one runner handles


# ------------------------------------------------------------------------------------------- tiles ---
def plane_tiles(pinfo, bmax=15.0, dec_min=-25.0):
    """HATS partitions (any order) whose centre has |b| < bmax and dec >= dec_min."""
    from astropy_healpix import HEALPix
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    out = []
    for k, g in pinfo.groupby("Norder"):
        hp = HEALPix(nside=2 ** int(k), order="nested")
        lon, lat = hp.healpix_to_lonlat(g.Npix.values)
        c = SkyCoord(lon.to(u.deg), lat.to(u.deg))
        b = c.galactic.b.deg
        ok = (np.abs(b) < bmax) & (c.dec.deg >= dec_min)
        for r, ra, de, bb in zip(g[ok].itertuples(), c.ra.deg[ok], c.dec.deg[ok], b[ok]):
            out.append(dict(id=f"{int(k)}_{int(r.Npix)}", order=int(k), npix=int(r.Npix), dir=int(r.Dir), ra=float(ra),
                            dec=float(de), b=float(bb), rows=int(r.num_rows)))
    return sorted(out, key=lambda t: (t["order"], t["npix"]))


def pilot_tiles(tiles, n=N_PILOT, seed=PILOT_SEED):
    pool = [t for t in tiles if ROWS_RANGE[0] <= t["rows"] <= ROWS_RANGE[1]]
    rng = np.random.default_rng(seed)
    return [pool[i] for i in sorted(rng.choice(len(pool), n, replace=False))]


def tile_radius_deg(order):
    """Radius of a cone that contains a HEALPix pixel of this order (1.5 x the pixel's mean size)."""
    return 1.5 * float(np.degrees(np.sqrt(4 * np.pi / (12 * 4 ** order))))


# ------------------------------------------------------------------------------------- photometry ---
def gaia_to_ztf(G, bp_rp):
    """Predicted (r, g) from Gaia G and BP-RP (DR2-to-PS1 polynomials, Evans et al. 2018, fitted for BP-RP up to about
    2.75); BP-RP missing -> 1.0. Redder than 2.75 (common in the reddened plane): the polynomials at 2.75, and r made
    brighter by 0.5 mag per mag of extra BP-RP (g unchanged), an approximation that gives red neighbours more light."""
    x0 = np.where(np.isfinite(bp_rp), np.asarray(bp_rp, float), 1.0)
    x = np.clip(x0, -0.5, 2.75)
    extra = np.clip(x0 - 2.75, 0.0, None)
    r = G - (-0.12879 + 0.24662 * x - 0.027464 * x ** 2 - 0.049465 * x ** 3) - 0.5 * extra
    g = G - (0.13518 - 0.46245 * x - 0.25171 * x ** 2 + 0.021349 * x ** 3)
    return r, g


def psf_weight(sep_arcsec, fwhm=FWHM_ARCSEC):
    s = fwhm / 2.355
    return np.exp(-0.5 * (np.asarray(sep_arcsec, float) / s) ** 2)


def flux_shares(mag_t, mags_n, seps):
    """Share of the total light at the target position from each neighbour: w_j / (1 + sum w), w_j = flux ratio x PSF."""
    w = 10 ** (-0.4 * (np.asarray(mags_n, float) - mag_t)) * psf_weight(seps)
    return w / (1.0 + w.sum())


def needed_share(rel_amp):
    """Smallest share of the light a neighbour must have to cause the target's periodic signal by varying 100% of its
    own flux. rel_amp: the target's fitted flux semi-amplitude at the period, relative to its median flux (shows_period),
    so noise does not inflate it. Returns (needed share, peak-to-peak flux fraction)."""
    d = min(2.0 * float(rel_amp), 1.0) if np.isfinite(rel_amp) else 0.0
    return EXPLAIN_FRAC * d, d


# ------------------------------------------------------------------------------- light curve tests ---
def period_match(found, true, tol=PERIOD_TOL):
    return bool(np.isfinite(found) and np.isfinite(true)) and any(abs(found - k * true) / (k * true) < tol
                                                                  for k in (1.0, 0.5, 2.0))


def shows_period(t, m, e, period):
    """(significant, flux semi-amplitude relative to the median flux) of the candidate period (and its half and double)
    in a light curve: a 1-term sinusoid fit at each, the best one tested with the Lomb-Scargle false-alarm probability
    of a single trial frequency (Baluev bound with one frequency)."""
    from astropy.timeseries import LombScargle
    t, m, e = (np.asarray(v, float) for v in (t, m, e))
    ok = np.isfinite(t) & np.isfinite(m) & np.isfinite(e) & (e > 0)
    t, m, e = t[ok], m[ok], e[ok]
    if len(t) < 15:
        return False, np.nan
    f = 10 ** (-0.4 * (m - np.median(m))); fe = f * e / 1.0857
    best = (np.inf, 0.0)
    for k in (1.0, 0.5, 2.0):
        ls = LombScargle(t, f, fe)
        P = float(ls.power(1.0 / (k * period)))
        n = len(t)
        fap = float((1 - P) ** ((n - 3) / 2))          # single-frequency false-alarm probability, standard normalisation
        y = ls.model(t, 1.0 / (k * period))
        amp = 0.5 * float(np.percentile(y, 99) - np.percentile(y, 1))
        if fap < best[0]:
            best = (fap, amp)
    return bool(best[0] < LS_FAP_MAX), best[1]


def prefetch_epoch(source_ids, cache, max_files=2, deadline=None):
    """Gaia DR4 epoch G light curves {source_id: (t, mag, err) or None if absent} for a set of sources, reading each bulk
    file (dr4engine) once. Sources whose file cannot be found, downloaded or read are returned in the error dict
    {source_id: message} (the caller records CONTAM_UNVERIFIED). At most max_files files per call (runner disk)."""
    import dr4engine as E
    want = {int(s) for s in source_ids}
    found, err = {}, {}
    if not want:
        return found, err
    try:
        ranges = E.discover("gdr4", cache)
    except Exception as ex:
        return found, {s: "discover: " + str(ex)[:100] for s in want}
    byfile = {}
    for sid in want:
        hp = E.healpix8(sid)
        key = next((v["epoch"] for r, v in ranges.items() if int(r.split("-")[0]) <= hp <= int(r.split("-")[1])), None)
        if key is None:
            err[sid] = f"no DR4 epoch file for HEALPix-8 {hp}"
        else:
            byfile.setdefault(key, set()).add(sid)
    for i, (key, sids) in enumerate(sorted(byfile.items())):
        if i >= max_files or (deadline is not None and time.time() > deadline):
            for s in sids: err[s] = "file or time limit"
            continue
        dest = os.path.join(cache, os.path.basename(key))
        try:
            E.fetch(key, dest)
            for sid, bands in E.light_curves(dest, min_points=15):
                if int(sid) in sids and "G" in bands:
                    found[int(sid)] = bands["G"]
            for s in sids:
                found.setdefault(s, None)
        except Exception as ex:
            for s in sids: err[s] = str(ex)[:120]
        finally:
            if os.path.exists(dest):
                os.remove(dest)                 # one file on disk at a time
    return found, err


def neighbours(target, field):
    """Gaia sources of the field within RAD_ARCSEC of the target (the target itself left out), with separation."""
    dra = (field.ra.values - target.ra + 180.0) % 360.0 - 180.0          # wraps at RA 0/360
    d = np.hypot(dra * np.cos(np.radians(target.dec)), field.dec.values - target.dec) * 3600
    k = (d <= RAD_ARCSEC) & (field.source_id.values != target.source_id)
    return field[k].assign(sep=d[k])


def explaining(target, lc, period, field):
    """(neighbours frame with share_r, share_g, explains columns, needed share, ptp flux fraction, target relative
    semi-amplitude at the period)."""
    nb = neighbours(target, field)
    rel = shows_period(*lc, period)[1]
    need, A = needed_share(rel)
    if len(nb) == 0:
        return nb.assign(share_r=[], share_g=[], explains=[]), need, A, rel
    rt, gt = gaia_to_ztf(np.array([target.G]), np.array([target.bp_rp]))
    rn, gn = gaia_to_ztf(nb.G.values, nb.bp_rp.values)
    sr = flux_shares(rt[0], rn, nb.sep.values); sg = flux_shares(gt[0], gn, nb.sep.values)
    return nb.assign(share_r=sr, share_g=sg, explains=sr >= need), need, A, rel


def could_detect(lc, rel_amp_needed):
    """True when a light curve could show a sinusoid of this relative flux semi-amplitude: needed >= DETECT_SIGMA x the
    1-sigma amplitude error of a sinusoid fit, sigma_robust x sqrt(2 / N)."""
    m = np.asarray(lc[1], float); m = m[np.isfinite(m)]
    if len(m) < 15 or not np.isfinite(rel_amp_needed):
        return False
    f = 10 ** (-0.4 * (m - np.median(m)))
    sig = 1.4826 * float(np.median(np.abs(f - np.median(f))))
    return bool(rel_amp_needed >= DETECT_SIGMA * sig * np.sqrt(2.0 / len(m)))


def contamination(target, lc, period, field, owned, ztf, epoch, epoch_err):
    """Contamination verdict for one detector hit.
    target: row (source_id, ra, dec, G, bp_rp); lc: (t, m, e) of the target's ZTF r light curve; field: every Gaia
    source of the tile (source_id, ra, dec, G, bp_rp, flag); owned: {gaia source_id: ZTF row index}; ztf: ZTF frame;
    epoch, epoch_err: from prefetch_epoch for the neighbours that can explain.
    A neighbour is cleared by a light curve only if that light curve could have shown the amplitude the neighbour would
    need (could_detect) and does not show the period. A neighbour whose own light curve shows the period explains the
    signal when its flux amplitude, times its PSF weight, reaches half of the target's: BLEND_DR4 / BLEND_ZTF; weaker
    -> CONTAM_POSSIBLE (both vary; not clean).
    Returns dict(verdict, n_neigh, n_explain, max_share_r, max_share_g, needed, amp_ptp, details)."""
    nb, need, A, rel_t = explaining(target, lc, period, field)
    out = dict(verdict="CLEAN", n_neigh=int(len(nb)), n_explain=int(nb.explains.sum()) if len(nb) else 0,
               max_share_r=float(nb.share_r.max()) if len(nb) else 0.0,
               max_share_g=float(nb.share_g.max()) if len(nb) else 0.0, needed=need, amp_ptp=A, details=[])
    if out["n_explain"] == 0:
        return out
    F_t = 10 ** (-0.4 * float(np.median(lc[1])))                     # target's median ZTF r flux
    fa_t = rel_t * F_t if np.isfinite(rel_t) else 0.0                # target's absolute flux semi-amplitude
    verdicts = []
    for row in nb[nb.explains].itertuples():
        sid = int(row.source_id)
        rn, _ = gaia_to_ztf(np.array([row.G]), np.array([row.bp_rp]))
        F_n = 10 ** (-0.4 * float(rn[0]))                            # neighbour's predicted r flux
        w = float(psf_weight(row.sep))
        need_rel = fa_t / (F_n * w) if F_n * w > 0 else np.inf        # relative amplitude the neighbour would need
        det = dict(source_id=sid, sep=float(row.sep), share_r=float(row.share_r), share_g=float(row.share_g),
                   flag=str(row.flag), need_rel_amp=float(need_rel), dr4=None, ztf=None)
        cleared, verdict_j = False, None
        if sid in epoch_err:
            det["dr4"] = "error: " + epoch_err[sid]
        elif epoch.get(sid) is not None:
            elc = epoch[sid]
            sig, a_n = shows_period(*elc, period)
            if sig:
                expl = np.isfinite(a_n) and a_n * F_n * w >= 0.5 * fa_t
                det["dr4"] = "same_period"; verdict_j = "BLEND_DR4" if expl else "CONTAM_POSSIBLE"
            elif could_detect(elc, min(need_rel, 1.0)):
                det["dr4"] = "no_period"; cleared = True
            else:
                det["dr4"] = "too_noisy"
        else:
            det["dr4"] = "absent"
        zi = owned.get(sid)
        if verdict_j != "BLEND_DR4" and zi is not None:
            z = ztf.iloc[zi]
            sig, n_amp = shows_period(z.t, z.m, z.e, period)
            fa_n = n_amp * 10 ** (-0.4 * float(np.median(z.m))) if np.isfinite(n_amp) else 0.0
            det["ztf"] = dict(significant=bool(sig), flux_amp_ratio=float(fa_n / fa_t) if fa_t > 0 else float("inf"))
            if sig and fa_n >= fa_t:
                verdict_j = "BLEND_ZTF"
            elif not sig and could_detect((z.t, z.m, z.e), min(fa_t / (10 ** (-0.4 * float(np.median(z.m)))), 1.0)):
                cleared = True
        out["details"].append(det)
        if verdict_j in ("BLEND_DR4", "BLEND_ZTF"):
            verdicts.append(verdict_j); continue
        if verdict_j == "CONTAM_POSSIBLE" or not cleared:
            verdicts.append("CONTAM_UNVERIFIED" if str(det["dr4"]).startswith("error") and verdict_j is None
                            else "CONTAM_POSSIBLE")
    for v in ("BLEND_DR4", "BLEND_ZTF", "CONTAM_UNVERIFIED", "CONTAM_POSSIBLE"):
        if v in verdicts:
            out["verdict"] = v; break
    return out


# ------------------------------------------------------------------------------------- crossmatch ---
def assign_owners(z, g):
    """Each ZTF object goes to the Gaia source with the largest predicted r flux x PSF weight within MATCH_ARCSEC.
    Returns {gaia source_id: ZTF row index} (several ZTF rows per source: the one with most epochs)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if z.empty or g.empty:
        return {}
    cz = SkyCoord(z.ra.values * u.deg, z.dec.values * u.deg); cg = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
    zi, gi, sep, _ = cg.search_around_sky(cz, MATCH_ARCSEC * u.arcsec)
    if len(zi) == 0:
        return {}
    r, _ = gaia_to_ztf(g.G.values, g.bp_rp.values)
    w = 10 ** (-0.4 * r[gi]) * psf_weight(sep.arcsec)
    df = pd.DataFrame(dict(zi=zi, gi=gi, w=w)).sort_values(["zi", "w"], ascending=[True, False])
    best = df.drop_duplicates("zi")
    nep = z.n.values
    owned = {}
    for a, b in zip(best.zi.values, best.gi.values):
        sid = int(g.source_id.values[b])
        if sid not in owned or nep[a] > nep[owned[sid]]:
            owned[sid] = int(a)
    return owned


def gaia_field(tile, cache):
    """Every Gaia DR4 source with G < G_FIELD_MAX in a partition (any order), cached."""
    p = os.path.join(cache, f"plane_gaiadr4_{tile['id']}.parquet")
    if os.path.exists(p):
        return pd.read_parquet(p)
    import pyvo, realsky as R
    k, npix = tile["order"], tile["npix"]
    span = 4 ** (12 - k) * 2 ** 35; lo = npix * span
    maxrec = 5_000_000
    q = f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.phot_variable_flag,
      g.phot_variable_best_class AS best_class_name, v.source_id AS vari_id
      FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.vari_summary AS v ON v.source_id = g.source_id
      WHERE g.source_id BETWEEN {lo} AND {lo + span - 1} AND g.phot_g_mean_mag < {G_FIELD_MAX}"""
    for i in range(12):                                  # about 50 min: survives a half-hour archive outage
        try:
            d = pyvo.dal.TAPService(R.GAIA_TAP if i % 2 == 0 else R.GAIA_TAP_FALLBACK).run_sync(
                q, maxrec=maxrec).to_table().to_pandas(); break
        except Exception:
            if i == 11:
                raise
            time.sleep(min(60 * (i + 1), 400))
    if len(d) >= maxrec:
        raise RuntimeError(f"Gaia query for {tile['id']} hit maxrec {maxrec}: table may be truncated")
    d.columns = [c.lower() for c in d.columns]               # TAP services differ in column-name case
    d = d.rename(columns={"phot_g_mean_mag": "G", "phot_variable_flag": "flag"})
    for c in ("flag", "best_class_name"):
        d[c] = d[c].astype(str).replace({"nan": "", "None": "", "--": ""}).str.strip().str.upper()
    d.to_parquet(p)
    return d


def target_rows(g, owned, gmin=G_TARGET[0], gmax=G_TARGET[1]):
    """Searched stars: own a ZTF light curve, G in range, not flagged VARIABLE, RUWE < 1.4 (no isolation cut: D1)."""
    m = g.source_id.isin(list(owned)) & g.G.between(gmin, gmax) & (g.flag != "VARIABLE") & (g.ruwe < 1.4)
    return g[m]


def constant_rows(g, owned, gmin=G_TARGET[0], gmax=G_TARGET[1]):
    """Matched constants, as exhaustive/common.constants: NON_VARIABLE, RUWE < 1.4 (an upper bound on false alarms)."""
    return target_rows(g, owned, gmin, gmax).pipe(lambda d: d[d.flag == "NON_VARIABLE"])


def vsx_periodic(v):
    """VSX entries with a period and a periodic type (eclipsing, pulsating, rotating), not uncertain (':')."""
    ty = v.Type.astype(str).str.upper()
    periodic = ty.str.contains(r"^(?:EA|EB|EW|E\b|ELL|RR|DSCT|HADS|SXPHE|CEP|DCEP|CW|RV|BCEP|GDOR|ROT|BY|RS|SPB|ACV|M\b|SR)")
    return v[(pd.to_numeric(v.Period, errors="coerce") > 0) & periodic & ~ty.str.contains(":")]


def interior(ra, dec, order, npix, margin_arcsec=EDGE_ARCSEC):
    """True for positions at least margin_arcsec inside HEALPix pixel (order, npix): 8 points on a circle of that radius
    all fall in the pixel. Stars nearer the edge are left out of the pilot (their neighbours may lie in the next
    partition, which is not read); the full run reads a margin instead (plane/FROZEN.md)."""
    from astropy_healpix import HEALPix
    import astropy.units as u
    hp = HEALPix(nside=2 ** order, order="nested")
    ra = np.asarray(ra, float); dec = np.asarray(dec, float)
    ok = np.ones(len(ra), bool)
    r = margin_arcsec / 3600.0
    for a in np.radians(np.arange(0, 360, 45)):
        d2 = np.clip(dec + r * np.sin(a), -90, 90)
        r2 = (ra + r * np.cos(a) / np.cos(np.radians(dec))) % 360
        ok &= hp.lonlat_to_healpix(r2 * u.deg, d2 * u.deg) == npix
    return ok
