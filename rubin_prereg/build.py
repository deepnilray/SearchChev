"""build.py - one shard of the prediction build (runs on GitHub Actions; reads no Rubin alert data).

For seeded random HATS order-5 tiles in the Rubin/ZTF overlap and night sky of the scoring window:
  * Gaia DR4 stars with a DR4 classifier class ECL, RR or LPV (most probable over classifiers, prob >= 0.5),
    plus SearchChev v2 catalogue stars (doi 10.5281/zenodo.24867256) in the tile;
  * ZTF DR23 r and g light curves (the objectid with the most epochs within 1.5" per filter);
  * Fourier ephemeris fit (core.fit_star), back-test z, events in the window (raw sigma; calibrated in merge.py);
  * constant-star controls: DR4 phot_variable_flag NON_VARIABLE, RUWE < 1.4, no class, ZTF r flat
    (reduced chi2 about the mean < 2 and Lomb-Scargle false-alarm probability > 0.01).
Usage: python build.py --shard I --nshards N --out DIR [--ntiles 80] [--footprint footprint.json]
"""
import argparse, json, os, sys, time, traceback
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core as C

HATS = "ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats"
TAPS = ["https://gaia.ari.uni-heidelberg.de/tap", "https://gea.esac.esa.int/tap-server/tap"]
SEED = 20261212
RA_RANGE, DEC_RANGE, BMIN = (30.0, 210.0), (-25.0, 5.0), 10.0
SPAN5 = 4 ** 7 * 2 ** 35
MATCH_AS = 1.5
CTRL_PER_TILE, CTRL_TRY = 30, 250
SEARCHCHEV = os.path.join(HERE, "..", "freeze", "catalogue_v2_core.csv")


def tiles(cache, footprint=None):
    import s3fs, io
    from astropy_healpix import HEALPix
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    fs = s3fs.S3FileSystem(anon=True)
    pi = pd.read_csv(io.BytesIO(fs.cat(f"{HATS}/partition_info.csv")))
    pi = pi[pi.Norder == 5].copy()
    lon, lat = HEALPix(nside=32, order="nested").healpix_to_lonlat(pi.Npix.values)
    c = SkyCoord(lon.to(u.deg), lat.to(u.deg))
    pi["ra"], pi["dec"], pi["b"] = c.ra.deg, c.dec.deg, np.abs(c.galactic.b.deg)
    ok = pi.ra.between(*RA_RANGE) & pi.dec.between(*DEC_RANGE) & (pi.b >= BMIN)
    pi = pi[ok]
    fp_used = False
    if footprint and os.path.exists(footprint):
        fp = json.load(open(footprint))
        if fp.get("status") == "ok" and not fp.get("truncated", True) and fp.get("active_pixels_nside8"):
            act = set(int(p) for p in fp["active_pixels_nside8"])
            pix8 = HEALPix(nside=8, order="nested").lonlat_to_healpix(pi.ra.values * u.deg, pi.dec.values * u.deg)
            keep = np.array([int(p) in act for p in pix8])
            if keep.sum() >= 20:
                pi, fp_used = pi[keep], True
    pi = pi.sort_values("Npix").sample(frac=1.0, random_state=SEED)
    return pi, fp_used


def tap(q):
    """Async TAP query; a truncated (OVERFLOW) result raises and is retried, then the tile fails loudly."""
    import pyvo
    for k in range(6):
        try:
            r = pyvo.dal.TAPService(TAPS[k % 2]).run_async(q, maxrec=3_000_000)
            if str(getattr(r, "query_status", "OK")).upper() == "OVERFLOW":
                raise RuntimeError("TAP result truncated (OVERFLOW)")
            return r.to_table().to_pandas()
        except Exception:
            if k == 5:
                raise
            time.sleep(15 * (k + 1))


def gaia(npix):
    lo, hi = npix * SPAN5, (npix + 1) * SPAN5 - 1
    g = tap(f"""SELECT source_id, ra, dec, pmra, pmdec, ref_epoch, phot_g_mean_mag, bp_rp, ruwe, phot_variable_flag
        FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo} AND {hi} AND phot_g_mean_mag BETWEEN 16.0 AND 21.0""")
    v = tap(f"""SELECT source_id, classifier_best_class_name, classifier_best_class_prob
        FROM gaiadr4.vari_classifier_result WHERE source_id BETWEEN {lo} AND {hi}""")
    g["phot_variable_flag"] = g["phot_variable_flag"].astype(str).replace({"nan": "", "None": "", "--": ""})
    if len(v):
        v["classifier_best_class_name"] = v["classifier_best_class_name"].astype(str)
        v = v.sort_values("classifier_best_class_prob", ascending=False).drop_duplicates("source_id")
        g = g.merge(v, on="source_id", how="left")
    else:
        g["classifier_best_class_name"], g["classifier_best_class_prob"] = "", np.nan
    return g


def map_class(name, prob):
    n = str(name).upper()
    if not np.isfinite(prob) or prob < 0.5:
        return None
    if n.startswith("ECL"):
        return "ECL"
    if n.startswith("RR"):
        return "RR"
    if n.startswith("LPV") or n.startswith("MIRA"):
        return "LPV"
    return None


def ztf_lightcurves(tile_dir, npix, ra, dec):
    """dict index -> {filterid: (t, m, e, objectid)} for target positions (best-sampled object per filter)."""
    import s3fs, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    fs = s3fs.S3FileSystem(anon=True)
    base = f"{HATS}/dataset/Norder=5/Dir={tile_dir}/Npix={npix}"
    parts = sorted(fs.glob(f"{base}/*.parquet")) or sorted(fs.glob(f"{base}.parquet"))
    if not parts:
        raise FileNotFoundError(base)
    tgt = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg)
    out = {}
    groups = []
    for p in parts:
        f = pq.ParquetFile(fs.open(p, block_size=32 << 20))
        groups += [(f, gi) for gi in range(f.metadata.num_row_groups)]
    for f, gi in groups:
        tb = f.read_row_group(gi, columns=["objectid", "filterid", "objra", "objdec", "nepochs", "lightcurve"])
        tb = tb.filter(pc.and_(pc.is_in(tb["filterid"], value_set=pa.array([1, 2], type=tb.schema.field("filterid").type)),
                               pc.greater_equal(tb["nepochs"], 40)))
        if tb.num_rows == 0:
            continue
        zc = SkyCoord(tb["objra"].to_numpy() * u.deg, tb["objdec"].to_numpy() * u.deg)
        idx, d2, _ = zc.match_to_catalog_sky(tgt)
        rows = np.where(d2.arcsec <= MATCH_AS)[0]
        if len(rows) == 0:
            continue
        lc = tb["lightcurve"].combine_chunks()
        fid, oid, ne = tb["filterid"].to_numpy(), tb["objectid"].to_numpy(), tb["nepochs"].to_numpy()
        for r in rows:
            k, fl = int(idx[r]), int(fid[r])
            if fl in out.get(k, {}) and out[k][fl][4] >= ne[r]:
                continue
            t = np.asarray(lc.field("hmjd")[r].values, float)
            m = np.asarray(lc.field("mag")[r].values, float)
            e = np.asarray(lc.field("magerr")[r].values, float)
            cf = np.asarray(lc.field("catflags")[r].values)
            ok = (cf == 0) & np.isfinite(m) & (e > 0) & (e < 0.2)
            out.setdefault(k, {})[fl] = (t[ok], m[ok], e[ok], int(oid[r]), int(ne[r]))
        del tb, lc
    return out


def ls_fap(t, m, e):
    from astropy.timeseries import LombScargle
    ls = LombScargle(t, m, e)
    f, p = ls.autopower(minimum_frequency=1 / 500.0, maximum_frequency=20.0, samples_per_peak=5,
                        method="fast")
    return float(ls.false_alarm_probability(p.max(), minimum_frequency=1 / 500.0, maximum_frequency=20.0))


def process_tile(tile, sc):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    g = gaia(int(tile.Npix))
    g["cls"] = [map_class(n, p) for n, p in zip(g.classifier_best_class_name, g.classifier_best_class_prob)]
    gc = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
    # SearchChev stars in this tile (matched to their DR4 counterpart at 1")
    g["searchchev"], g["p_start"] = False, np.nan
    # match by position where the catalogue has one, else by identical source_id (DR3 ids mostly persist in DR4)
    pairs = []
    sp = sc[sc.ra.notna() & sc.dec.notna()]
    if len(sp) and len(g):
        s = SkyCoord(sp.ra.values * u.deg, sp.dec.values * u.deg)
        i, d2, _ = s.match_to_catalog_sky(gc)
        pairs += [(int(i[j]), sc.index.get_loc(sp.index[j])) for j in np.where(d2.arcsec <= 1.0)[0]]
    pos = {sid: k for k, sid in enumerate(g.source_id.to_numpy())}
    for j in np.flatnonzero(sc.ra.isna().to_numpy()):
        k = pos.get(int(sc.source_id.iat[j]))
        if k is not None:
            pairs.append((k, j))
    if pairs:
        for k, j in pairs:
            g.loc[g.index[k], "searchchev"] = True
            g.loc[g.index[k], "p_start"] = float(sc.P.iat[j])
            if g.cls.iat[k] is None:
                g.loc[g.index[k], "cls"] = "ECL" if sc.channel.iat[j] == "eclipse" else "PER"
    var = g[g.cls.notna()].copy()
    # controls: candidates drawn before any light curve is read (seeded by tile)
    anyclass = g.classifier_best_class_name.fillna("").astype(str).str.strip().replace({"nan": "", "None": ""}) != ""
    flagged = g[(g.phot_variable_flag.isin(["VARIABLE", "POSSIBLE"])) | g.cls.notna() | anyclass | g.searchchev]
    cand = g[(g.phot_variable_flag == "NON_VARIABLE") & (g.ruwe < 1.4) & g.cls.isna() & ~anyclass & ~g.searchchev
             & g.phot_g_mean_mag.between(16.5, 20.8)]
    if len(flagged) and len(cand):
        fc = SkyCoord(flagged.ra.values * u.deg, flagged.dec.values * u.deg)
        _, d2, _ = SkyCoord(cand.ra.values * u.deg, cand.dec.values * u.deg).match_to_catalog_sky(fc)
        cand = cand[d2.arcsec > 5.0]
    cand = cand.sample(n=min(CTRL_TRY, len(cand)), random_state=SEED + int(tile.Npix))
    tg = pd.concat([var.assign(role="var"), cand.assign(role="ctl")], ignore_index=True)
    lcs = ztf_lightcurves(int(tile.Dir), int(tile.Npix), tg.ra.values, tg.dec.values)
    stars, events, bt, ctl = [], [], [], []
    for k, row in tg.iterrows():
        if 2 not in lcs.get(k, {}):
            continue
        t, m, e, oid, _ = lcs[k][2]
        if len(t) < 40:
            continue
        med = float(np.median(m))
        base = dict(star_id=f"G4_{int(row.source_id)}", source_id=int(row.source_id), ra=row.ra, dec=row.dec,
                    pmra=row.pmra, pmdec=row.pmdec, ref_epoch=row.ref_epoch, G=row.phot_g_mean_mag,
                    bp_rp=row.bp_rp, tile=int(tile.Npix), ztf_oid_r=oid, n_r=len(t), median_r=med)
        if row.role == "ctl":
            if len(ctl) >= CTRL_PER_TILE or len(t) < 100 or not (C.MAG_LO <= med <= C.MAG_HI):
                continue
            chi = float(np.sum(((m - np.average(m, weights=1 / e ** 2)) / e) ** 2) / (len(t) - 1))
            if chi >= 2.0:
                continue
            fap = ls_fap(t, m, e)
            if fap <= 0.01:
                continue
            ctl.append(dict(base, chi2r_const=chi, ls_fap=fap, gaia_flag=row.phot_variable_flag))
            continue
        cls = row.cls
        p0 = row.p_start if np.isfinite(row.p_start) else None
        try:
            f = C.fit_star(t, m, e, cls, p0)
        except Exception:
            f = None
        if f is None or f["theta"] > 0.6:
            continue
        rec = dict(base, cls=cls, gaia_class=row.classifier_best_class_name,
                   gaia_class_prob=row.classifier_best_class_prob, searchchev=bool(row.searchchev),
                   P_catalogue=row.p_start,
                   P=f["P"], sigma_P=float(np.sqrt(f["cov"][0, 0])), tref_hmjd=f["tref"], chi2r=f["chi2r"],
                   theta=f["theta"], K=C.K_HARM[cls], coef_r=json.dumps([float(x) for x in f["c"]]),
                   coef_g="", n_g=0)
        if 1 in lcs[k]:
            tg_, mg, eg, _, _ = lcs[k][1]
            if len(tg_) >= 3 * (2 * C.K_HARM[cls] + 1):
                rec["coef_g"] = json.dumps([float(x) for x in C.linfit(tg_, mg, eg, f["P"], f["tref"], C.K_HARM[cls])])
                rec["n_g"] = len(tg_)
        stars.append(rec)
        kinds = ["faint"] if cls == "ECL" else (["bright"] if cls == "RR" else ["bright", "faint"])
        for kind in kinds:
            for ev in C.events_in_window(f, kind, row.ra, row.dec, w0=C.W0_MJD_UTC - 30, w1=C.W1_MJD_UTC + 30):
                events.append(dict(star_id=rec["star_id"], cls=cls, median_r=med, P=f["P"], **ev))
        try:
            z = C.backtest_z(t, m, e, cls, p0)
        except Exception:
            z = None
        if z:
            bt.append(dict(star_id=rec["star_id"], cls=cls, **z))
    return stars, events, bt, ctl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, default=2)
    ap.add_argument("--ntiles", type=int, default=80)
    ap.add_argument("--footprint", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    pi, fp_used = tiles("/tmp", a.footprint)
    pick = pi.head(a.ntiles)
    mine = pick.iloc[a.shard::a.nshards]
    sc = pd.read_csv(SEARCHCHEV, usecols=["source_id", "ra", "dec", "P", "channel"])
    acc = {k: [] for k in ("stars", "events", "backtest", "controls")}
    log = dict(shard=a.shard, footprint_used=fp_used, tiles_available=len(pi),
               tiles_selected=[int(x) for x in pick.Npix], tiles_done=[], tiles_failed={})
    for tile in mine.itertuples():
        try:
            out = process_tile(tile, sc)
            for k, v in zip(acc, out):
                acc[k] += v
            log["tiles_done"].append(int(tile.Npix))
        except Exception as ex:
            log["tiles_failed"][int(tile.Npix)] = repr(ex)[:300]
            traceback.print_exc()
        for k, v in acc.items():
            pd.DataFrame(v).to_csv(os.path.join(a.out, f"{k}_shard{a.shard}.csv"), index=False)
        json.dump(log, open(os.path.join(a.out, f"log_shard{a.shard}.json"), "w"), indent=1)
        print(f"tile {tile.Npix}: stars {len(acc['stars'])} events {len(acc['events'])} "
              f"controls {len(acc['controls'])}", flush=True)


if __name__ == "__main__":
    main()
