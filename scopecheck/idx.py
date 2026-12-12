"""SCoPe lookup: rows of one SCoPe bundle (zip of field parquets) for a candidate list.
usage: CAND=ids.csv python -I scopecheck/idx.py bundle.zip idx_<bundle>.parquet
CAND has source_id (Gaia EDR3/DR3 id) and, optionally, ra and dec: with positions, every SCoPe row within POS_ARCSEC
(default 10) of a candidate is kept as well as the rows with a matching Gaia id. Output rows carry gaia_id, ra, dec."""
import sys, io, zipfile, glob, os
import numpy as np
import pandas as pd, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc

POS_ARCSEC = float(os.environ.get("POS_ARCSEC", "10"))
if os.environ.get('CAND'):
    d = pd.read_csv(os.environ['CAND'])
else:
    d = pd.concat([pd.read_csv(f) for f in glob.glob('/tmp/rr/shards/*/*/dossier.csv')]).drop_duplicates('source_id')
    d = d[d.auto_grade.isin(['A', 'B'])]
ids = pa.array(d.source_id.astype('int64').values)
use_pos = {'ra', 'dec'} <= set(d.columns) and len(d) > 0
if use_pos:
    cra, cdec = np.radians(d.ra.astype(float).values), np.radians(d.dec.astype(float).values)
    cell = POS_ARCSEC / 3600.0                                     # dec cells of one search radius
    cells = set()
    for x in np.floor(d.dec.astype(float).values / cell).astype(np.int64):
        cells.update((x - 1, x, x + 1))
    cells = np.array(sorted(cells), dtype=np.int64)


def near_any(ra, dec):
    """Boolean mask of rows within POS_ARCSEC of any candidate (dec-cell pre-filter, then exact separation)."""
    m = np.isin(np.floor(dec / cell).astype(np.int64), cells)
    out = np.zeros(len(ra), bool)
    if not m.any():
        return out
    idx = np.where(m)[0]
    r1, d1 = np.radians(ra[idx])[:, None], np.radians(dec[idx])[:, None]
    hav = np.sin((d1 - cdec) / 2) ** 2 + np.cos(d1) * np.cos(cdec) * np.sin((r1 - cra) / 2) ** 2
    sep = np.degrees(2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))) * 3600
    out[idx] = (sep <= POS_ARCSEC).any(axis=1)
    return out


SKIP = {"vnv", "pnp"}
z = zipfile.ZipFile(sys.argv[1]); parts = []
for n in z.namelist():
    if not n.endswith('.parquet'):
        continue
    with z.open(n) as fh:
        f = pq.ParquetFile(io.BytesIO(fh.read()))
    na = f.schema.names; cls = sorted({c[:-4] for c in na if c.endswith('_xgb')} - SKIP)
    if use_pos and not ('ra' in na and 'dec' in na):
        raise SystemExit(f"{n}: no ra/dec columns; the position match cannot run (no index file written)")
    pos = use_pos
    cols = ["Gaia_EDR3___id", "period", "field", "filter", "vnv_dnn", "vnv_xgb"] + (["ra", "dec"] if pos else []) + \
        [f"{c}_{m}" for c in cls for m in ("xgb", "dnn") if f"{c}_{m}" in na]
    for b in f.iter_batches(batch_size=200000, columns=cols):
        keep = pc.fill_null(pc.is_in(b["Gaia_EDR3___id"], value_set=ids), False).to_numpy(zero_copy_only=False)
        if pos:
            keep = keep | near_any(b["ra"].to_numpy(zero_copy_only=False).astype(float), b["dec"].to_numpy(zero_copy_only=False).astype(float))
        if not keep.any():
            continue
        x = b.filter(pa.array(keep)).to_pandas()
        cl = [c for c in cls if f"{c}_dnn" in x and f"{c}_xgb" in x]
        sc = pd.DataFrame({c: x[[f"{c}_xgb", f"{c}_dnn"]].max(axis=1) for c in cl})
        o = sc.values.argsort(axis=1)[:, ::-1]; nm = sc.columns.values; ix = range(len(sc))
        parts.append(pd.DataFrame(dict(
            gaia_id=x.Gaia_EDR3___id.fillna(-1).astype('int64').values, period=x.period.astype('float64').values,
            field=x.field.astype('int16').values, filter=x['filter'].astype('int8').values, vnv_xgb=x.vnv_xgb.values,
            vnv_dnn=x.vnv_dnn.values,
            **(dict(ra=x.ra.astype('float64').values, dec=x.dec.astype('float64').values) if pos else {}),
            class1=nm[o[:, 0]], p1=sc.values[ix, o[:, 0]], class2=nm[o[:, 1]], p2=sc.values[ix, o[:, 1]])))
r = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["gaia_id", "period", "field", "filter", "vnv_xgb", "vnv_dnn"] +
                                                                    (["ra", "dec"] if use_pos else []) + ["class1", "p1", "class2", "p2"])
r.to_parquet(sys.argv[2], index=False); print(sys.argv[1], len(r), r.gaia_id.nunique() if len(r) else 0)
