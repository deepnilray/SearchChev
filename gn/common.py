"""Shared helpers for the Gaia DR4 novelty search (anonymous TAP access, 50,000-row pages)."""
import base64, json, os, re, time
import numpy as np

PAGE = 50000
CLS_TAB, CLS_COL = "gaiadr4.vari_classifier_result", "classifier_best_class_name"
SID_MAX = 6917528997577384320          # largest possible Gaia source_id (HEALPix 12 index < 12*4^12, times 2^35)

def tap():
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    return Gaia

def run(G, adql, tries=6):
    for k in range(tries):
        try:
            return G.launch_job_async(adql).get_results()
        except Exception as e:
            if k == tries - 1:
                raise
            time.sleep(min(300, 15 * 2 ** k))

UNSUP_COLS = "source_id, model_name, latent_coordinates"

def page(G, lo, hi, size=PAGE, table="gaiadr4.vari_unsupervised", cols=UNSUP_COLS):
    """rows of one table with lo < source_id < hi, in source_id order, at most `size` rows.
    No JOIN: the ESA archive answers sorted pages only for single-table queries (probe 26 Dec 2026)."""
    return run(G, f"SELECT TOP {int(size)} {cols} FROM {table} "
                  f"WHERE source_id > {int(lo)} AND source_id < {int(hi)} ORDER BY source_id ASC")

def dec(x):
    return x.decode() if isinstance(x, bytes) else str(x)

def parse(v):
    try:
        if v is np.ma.masked:
            return np.array([])
        if isinstance(v, (list, tuple, np.ndarray)):
            a = np.asarray(np.ma.filled(v, np.nan) if np.ma.isMaskedArray(v) else v, float)
        else:
            a = np.array([float(x) for x in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", dec(v))])
        return a if np.ndim(a) == 1 else np.array([])
    except Exception:
        return np.array([])

def unpack(t):
    """astropy table -> (source_id int64, model str, X (n,18), label str, valid mask)"""
    sid = np.asarray(t["source_id"], np.int64)
    model = np.array([dec(m) for m in t["model_name"]])
    lab = np.array([dec(c) if c is not np.ma.masked and dec(c) not in ("--", "", "None") else "NONE" for c in t["cls"]]) \
        if "cls" in t.colnames else np.full(len(sid), "NONE")
    vecs = [parse(v) for v in t["latent_coordinates"]]
    ok = np.array([len(v) == 18 and np.isfinite(v).all() for v in vecs])
    X = np.zeros((len(vecs), 18))
    for i, (v, k) in enumerate(zip(vecs, ok)):
        if k:
            X[i] = v
    return sid, model, X, lab, ok

def walk(G, lo, hi, on_rows, log=print, max_pages=None, size=PAGE, table="gaiadr4.vari_unsupervised", cols=UNSUP_COLS):
    """keyset pagination over lo < source_id < hi. The last source_id of a full page is re-read on the next page
    (a source can have two model rows), so no row is lost or counted twice."""
    last, n_pages, n_rows = lo, 0, 0
    while True:
        t0 = time.time(); t = page(G, last, hi, size, table, cols)
        n = len(t)
        if n_pages == 0:
            log(f"first page {n} rows in {time.time() - t0:.1f}s")
        if n == 0:
            break
        sid = np.asarray(t["source_id"], np.int64)
        if n == size:
            keep = sid < sid.max()
            if not keep.any():
                raise RuntimeError("a single source_id fills a whole page")
            t = t[keep]; new_last = int(sid[keep].max())
        else:
            new_last = int(sid.max())
        on_rows(t)
        n_pages += 1; n_rows += len(t); last = new_last
        if n_pages % 20 == 0:
            log(f"pages {n_pages} rows {n_rows}")
        if max_pages and n_pages >= max_pages:
            break
        if n < size:
            log(f"short page of {n} rows (fewer than {size}): continuing until an empty page")
    return n_pages, n_rows

def seal(obj):
    from nacl.public import PublicKey, SealedBox
    here = os.path.dirname(os.path.abspath(__file__))
    pk = PublicKey(base64.b64decode(open(os.path.join(here, "seal_pubkey.txt")).read().strip()))
    return base64.b64encode(SealedBox(pk).encrypt(json.dumps(obj, default=float).encode())).decode()

def print_sealed(b64):
    print("SEALED_BEGIN"); [print(b64[i:i + 1000]) for i in range(0, len(b64), 1000)]; print("SEALED_END", flush=True)
