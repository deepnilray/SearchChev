"""Batched ZTF DR23 light-curve reader (IRSA HATS parquet on S3, anonymous): one pass per partition for many positions."""
import io, math, sys, os, time
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import xmatch

HATS = "ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats"
_P = None


def pinfo():
    global _P
    if _P is None:
        import s3fs
        _P = pd.read_csv(io.BytesIO(s3fs.S3FileSystem(anon=True).cat(f"{HATS}/partition_info.csv")))
    return _P


def partitions(ra, dec):
    """(Norder, Npix) for every position; -1 when outside ZTF coverage."""
    from astropy_healpix import HEALPix
    import astropy.units as u
    p = pinfo(); ra = np.asarray(ra); dec = np.asarray(dec)
    K = np.full(len(ra), -1); N = np.full(len(ra), -1)
    for k in sorted(p.Norder.unique()):
        npix = HEALPix(nside=2 ** int(k), order="nested").lonlat_to_healpix(ra * u.deg, dec * u.deg)
        have = set(p.Npix[p.Norder == k].tolist())
        hit = np.array([int(n) in have for n in npix]) & (K < 0)
        K[hit] = k; N[hit] = npix[hit]
    return K, N


def _one(args):
    import s3fs, pyarrow.parquet as pq
    k, npix, ids, ra, dec, rad = args
    d = (npix // 10000) * 10000
    for att in range(4):
        try:
            fs = s3fs.S3FileSystem(anon=True)
            f = pq.ParquetFile(fs.open(f"{HATS}/dataset/Norder={k}/Dir={d}/Npix={npix}/part0.snappy.parquet", block_size=32 << 20))
            out = {i: [] for i in ids}
            for g in range(f.metadata.num_row_groups):
                pos = f.read_row_group(g, columns=["objra", "objdec"]).to_pandas()
                idx, sep = xmatch(ra, dec, pos.objra.values, pos.objdec.values, rad)
                hit = np.where(np.isfinite(sep))[0]
                if not hit.size: continue
                rows = f.read_row_group(g, columns=["filterid", "fieldid", "rcid", "lightcurve"]).take(np.unique(idx[hit])).to_pylist()
                where = {int(j): r for j, r in zip(np.unique(idx[hit]), rows)}
                for h in hit:
                    r = where[int(idx[h])]; lc = r["lightcurve"]; ok = np.array(lc["catflags"]) == 0
                    out[ids[h]].append(dict(band="gri"[r["filterid"] - 1], field=r["fieldid"], rcid=r["rcid"], sep=float(sep[h]),
                                            t=np.array(lc["hmjd"])[ok] + 2400000.5, m=np.array(lc["mag"])[ok], e=np.array(lc["magerr"])[ok]))
            return out, None
        except Exception as ex:
            err = str(ex)[:200]; time.sleep(15 * (att + 1))
    return {i: [] for i in ids}, f"partition {k}/{npix}: {err}"


def fetch(df, idcol="source_id", rad=2.0, workers=4, log=print):
    """df with idcol, ra, dec -> (dict id -> list of light curves, list of errors, set of ids outside coverage)."""
    K, N = partitions(df.ra.values, df.dec.values)
    df = df.assign(K=K, N=N); outside = set(df[idcol][df.K < 0])
    jobs = [(int(k), int(n), g[idcol].tolist(), g.ra.values, g.dec.values, rad) for (k, n), g in df[df.K >= 0].groupby(["K", "N"])]
    res, errs = {}, []
    log(f"ZTF: {len(df)-len(outside)} positions in {len(jobs)} partitions")
    with ThreadPoolExecutor(workers) as ex:
        for j, (o, e) in enumerate(ex.map(_one, jobs)):
            res.update(o)
            if e: errs.append(e)
            if j % 20 == 0: log(f"ZTF partitions done {j+1}/{len(jobs)}")
    return res, errs, outside


def best_curve(lcs, band_pref="r", maxsep=2.0):
    """Choose the single longest light curve in the preferred band (else any), nearest first."""
    c = [x for x in lcs if x["sep"] <= maxsep and len(x["t"]) >= 30]
    if not c: return None
    pref = [x for x in c if x["band"] == band_pref] or c
    return max(pref, key=lambda x: len(x["t"]))
