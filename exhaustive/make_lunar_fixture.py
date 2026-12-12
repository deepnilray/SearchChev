"""Builds the real-star fixture for the lunar-alias unit test (deviation 2, EXHAUSTIVE.md): one known RRc whose period
lies in the 0.345 d lunar-harmonic window (1.0351 d / 3, +-0.5%), with its public ZTF DR r-band light curve.
Known = classified RRc in the Gaia DR3 SOS RR Lyrae table (gaiadr3.vari_rrlyrae, Clementini et al. 2023).
Writes exhaustive/tests/data/lunar_rrc.csv (mjd, mag, magerr) and lunar_rrc.json.  Runs on GitHub Actions only."""
import io, json, os, sys, time
import numpy as np, pandas as pd, requests
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from lunar_alias import lunar_class, lunar_verdict, LUNAR_HARMONIC

P0 = min(LUNAR_HARMONIC, key=lambda w: abs(w - 0.345))
LO, HI = P0 * 0.996, P0 * 1.004            # inside the 0.5% window with margin
TAP = ["https://gea.esac.esa.int/tap-server/tap/sync", "https://gaia.ari.uni-heidelberg.de/tap/sync"]
Q = (f"SELECT TOP 40 r.source_id, s.ra, s.dec, s.phot_g_mean_mag, r.p1_o FROM gaiadr3.vari_rrlyrae AS r "
     f"JOIN gaiadr3.gaia_source AS s ON s.source_id = r.source_id WHERE r.best_classification = 'RRc' "
     f"AND r.p1_o BETWEEN {LO:.6f} AND {HI:.6f} AND s.dec > -20 AND s.phot_g_mean_mag BETWEEN 13.5 AND 16.0 "
     f"AND s.ruwe < 1.4 ORDER BY s.phot_g_mean_mag")
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def get(url, **kw):
    for k in range(4):
        try:
            r = requests.get(url, timeout=120, **kw); r.raise_for_status(); return r
        except Exception as e:
            print("retry", url, repr(e)[:120], flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError(url)


def main():
    cand = None
    for u in TAP:
        try:
            cand = pd.read_csv(io.StringIO(get(u, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q)).text)); break
        except Exception as e:
            print("TAP failed", u, repr(e)[:150])
    if cand is None or not len(cand):
        sys.exit("no RRc candidates")
    print(len(cand), "Gaia DR3 RRc in window", round(LO, 5), round(HI, 5))
    from astropy.timeseries import LombScargle
    for c in cand.itertuples():
        try:
            lc = pd.read_csv(io.StringIO(get(IRSA, params=dict(POS=f"CIRCLE {c.ra} {c.dec} 0.0004", BANDNAME="r", FORMAT="csv")).text))
        except Exception as ex:
            print("IRSA failed", c.source_id, repr(ex)[:120]); continue
        if not len(lc):
            continue
        lc = lc[(lc.catflags == 0) & np.isfinite(lc.mag)]
        if lc.oid.nunique() > 1:
            lc = lc[lc.oid == lc.oid.value_counts().idxmax()]
        if len(lc) < 150:
            continue
        f, pw = LombScargle(lc.mjd, lc.mag, lc.magerr).autopower(minimum_frequency=1 / 1.0, maximum_frequency=1 / 0.2, samples_per_peak=20)
        p = float(1 / f[np.argmax(pw)])
        if abs(p / c.p1_o - 1) > 0.002 or lunar_class(p) != "HARMONIC":
            print("skip", c.source_id, "ztf P", round(p, 6), "gaia P", c.p1_o); continue
        v, r = lunar_verdict(p, lc.mjd.values, lc.mag.values, lc.magerr.values)
        os.makedirs(os.path.join(HERE, "tests", "data"), exist_ok=True)
        lc[["mjd", "mag", "magerr"]].round(6).to_csv(os.path.join(HERE, "tests", "data", "lunar_rrc.csv"), index=False)
        meta = dict(gaia_dr3_source_id=int(c.source_id), ra=float(c.ra), dec=float(c.dec), G=float(c.phot_g_mean_mag),
                    gaia_dr3_p1_o=float(c.p1_o), ztf_ls_period=p, ztf_oid=int(lc.oid.iat[0]), n=len(lc), window=P0,
                    lunar_verdict_at_build=v, lunar_test_at_build={k: (float(x) if isinstance(x, (float, np.floating)) else x) for k, x in r.items()},
                    source="Gaia DR3 vari_rrlyrae (best_classification RRc); ZTF public light curve via IRSA nph_light_curves, catflags 0, r band",
                    built=time.strftime("%Y-%m-%d"))
        json.dump(meta, open(os.path.join(HERE, "tests", "data", "lunar_rrc.json"), "w"), indent=1)
        print(json.dumps(meta, indent=1)); return
    sys.exit("no RRc with a matching ZTF period in the window")


if __name__ == "__main__":
    main()
