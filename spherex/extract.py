"""SPHEREx forced photometry for one target plus 8 blank control spots.

Rows: spot (0 = target, 1..8 = blank), lambda um, width um, flux uJy, err uJy,
mjd, detector, reduced chi2, masked pixels, neighbours fitted.

usage: python extract.py LIST INDEX OUT.npz      (one star of lists/LIST.csv)
"""
import csv, hashlib, io, os, sys, warnings, logging
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

import ext
from common import tap, cone_vizier, move, sep, num

warnings.filterwarnings("ignore")
logging.disable(50)
HERE = os.path.dirname(os.path.abspath(__file__))
THREADS = int(os.environ.get("THREADS", "24"))
NBLANK = 8
COLS = "spot lam width flux err mjd det chi2 nmask nneigh".split()
BAD = sum(1 << i for i in (0, 1, 2, 6, 9, 10, 11, 14, 15, 19))
UJY = ext.SR * 1e12
S3 = "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
CAL = {d: dict(np.load(os.path.join(HERE, "ref", f"cal{d}.npz"))) for d in range(1, 7)}


class Failure(Exception):
    """A star that could not be extracted; the message is the reason."""


def neighbours(ra, dec, radius=200.0):
    """Gaia DR3 (epoch 2016) sources, from IRSA with VizieR as the fallback."""
    try:
        rows = tap("select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag from gaia_dr3_source "
                   "where contains(point('ICRS',ra,dec),"
                   f"circle('ICRS',{ra:.7f},{dec:.7f},{radius/3600:.6f}))=1 "
                   "and phot_g_mean_mag<20.7")
        out = [(r["source_id"], float(r["ra"]), float(r["dec"]), num(r["pmra"], 0.),
                num(r["pmdec"], 0.), float(r["phot_g_mean_mag"])) for r in rows]
    except IOError:
        out = [(s["id"], s["ra"], s["dec"], s["pmra"], s["pmdec"], s["G"])
               for s in cone_vizier(ra, dec, radius)]
    return out


def blank_spots(t, ra, dec, nb):
    """Positions 35-80 arcsec from the target with no Gaia source within 13 arcsec.

    Next to a G<11 star the spots sit at the target's distance from that star."""
    rng = np.random.default_rng(int(hashlib.sha256(t["name"].encode()).hexdigest()[:12], 16))
    cd = np.cos(np.radians(dec))
    src = np.array([move(n[1], n[2], n[3], n[4], 9.5) for n in nb]).reshape(-1, 2)

    def clear(a, d, spots, space):
        if len(src) and sep(src[:, 0], src[:, 1], a, d).min() <= 13:
            return False
        return all(sep(a, d, *s) > space for s in spots)

    spots = []
    bright = [n for n in nb if n[5] < 11 and n[0] != t["gaia_id"]
              and 1.5 < sep(n[1], n[2], ra, dec) < 90]
    if bright:
        br = min(bright, key=lambda n: n[5])
        ba, bd = move(br[1], br[2], br[3], br[4], 9.5)
        dx, dy = (ra - ba) * cd * 3600, (dec - bd) * 3600
        r, ang0 = np.hypot(dx, dy), np.arctan2(dy, dx)
        cand = []
        for k in range(1, 72):
            an = ang0 + k * 2 * np.pi / 72
            a, d = ba + r * np.cos(an) / cd / 3600, bd + r * np.sin(an) / 3600
            if sep(a, d, ra, dec) > 20:
                cand.append((a, d))
        for i in rng.permutation(len(cand)):
            if len(spots) < NBLANK and clear(*cand[i], spots, 12):
                spots.append(cand[i])
    n_circle = len(spots)
    for space in (20, 12):
        for _ in range(3000):
            if len(spots) >= NBLANK:
                break
            r = np.sqrt(rng.uniform(35 ** 2, 80 ** 2))
            an = rng.uniform(0, 2 * np.pi)
            a, d = ra + r * np.cos(an) / cd / 3600, dec + r * np.sin(an) / 3600
            if clear(a, d, spots, space):
                spots.append((a, d))
    if len(spots) < 4:
        raise Failure(f"only {len(spots)} blank spots (crowded field)")
    return spots, n_circle


def fit_spot(C, im, fl, va, x0, y0, X, Y, nbpix):
    """PSF + quadratic background + neighbour PSFs within R<3.6 pixels."""
    ny, nx = im.shape
    yy, xx = np.mgrid[:ny, :nx]
    R = np.hypot(xx - x0, yy - y0)
    good = np.isfinite(im) & np.isfinite(va) & (va > 0) & ((fl & BAD) == 0)
    ok = (R < 3.6) & good
    if ((R < 1.5) & ~good).sum() > 1 or ok.sum() < 25:
        return None
    u, v = (xx - x0) / 4, (yy - y0) / 4
    cols = [ext.psf(C, X, Y, xx - x0, yy - y0), 1 + 0 * u, u, v, u * u, u * v, v * v]
    nn = 0
    for p, q in nbpix:
        if .35 < np.hypot(p - x0, q - y0) < 5:
            cols.append(ext.psf(C, X, Y, xx - p, yy - q))
            nn += 1
    A = np.array([c[ok] for c in cols]).T
    W = va[ok] ** -.5
    co, *_ = np.linalg.lstsq(A * W[:, None], im[ok] * W, rcond=None)
    cov = np.linalg.pinv((A * W[:, None]).T @ (A * W[:, None]))
    chi = (((A @ co - im[ok]) * W) ** 2).sum() / max(1, ok.sum() - len(co))
    return (co[0] * UJY, np.sqrt(max(cov[0, 0], 0) * max(1, chi)) * UJY, chi,
            ((R < 3.6) & ~good).sum(), nn)


def exposure(t, nb, spots, x):
    """All spots of one exposure."""
    url, mjd, det, _ = x
    yr = 2000 + (mjd - 51544.5) / 365.25
    ra, dec = move(t["ra"], t["dec"], t["pmra"], t["pmdec"], yr - t["ref_epoch"])
    F = ext.RF(S3 + url.split("/data/spherex/")[1])
    h = fits.open(F, lazy_load_hdus=True)
    H = h[1].header
    N, M = H["NAXIS1"], H["NAXIS2"]
    w = WCS(H)
    pos = [(ra, dec)] + spots
    xy = np.array(w.all_world2pix([p[0] for p in pos], [p[1] for p in pos], 0)).T
    inside = [6 < a < N - 7 and 6 < b < M - 7 for a, b in xy]
    if not inside[0]:
        return []
    use = xy[inside]
    x1, y1 = np.floor(use.min(0)).astype(int) - 7
    x2, y2 = np.ceil(use.max(0)).astype(int) + 8
    x1, y1, x2, y2 = max(x1, 0), max(y1, 0), min(x2, N), min(y2, M)
    sl = (slice(y1, y2), slice(x1, x2))
    im, fl, va, zo = [np.array(h[e].section[sl]) for e in ("IMAGE", "FLAGS", "VARIANCE", "ZODI")]
    im = im.astype(float) - zo
    fl, va = fl.astype(np.int64), va.astype(float)
    if nb:
        a, d = move(np.array([n[1] for n in nb]), np.array([n[2] for n in nb]),
                    np.array([n[3] for n in nb]), np.array([n[4] for n in nb]), yr - 2016.0)
        nbxy = np.array(w.all_world2pix(a, d, 0)).T
        own = np.array([n[0] == t["gaia_id"] for n in nb]) | (
            np.hypot(*(nbxy - xy[0]).T) < .35)
        nbxy = nbxy[~own]
    else:
        nbxy = np.empty((0, 2))
    C = CAL[det]
    out = []
    for i, (fx, fy) in enumerate(xy):
        if not inside[i]:
            continue
        X, Y = fx + 1, fy + 1
        at = [[np.interp(Y, C["Y"], np.arange(len(C["Y"])))],
              [np.interp(X, C["X"], np.arange(len(C["X"])))]]
        lam, bw = [map_coordinates(C["V"][:, :, k], at, order=1)[0] for k in (0, 1)]
        cx, cy = int(round(fx)) - x1 - 6, int(round(fy)) - y1 - 6
        cx, cy = max(cx, 0), max(cy, 0)
        box = (slice(cy, cy + 13), slice(cx, cx + 13))
        x0, y0 = fx - x1 - cx, fy - y1 - cy
        near = [(p - x1 - cx, q - y1 - cy) for p, q in nbxy
                if abs(p - fx) < 6 and abs(q - fy) < 6]
        r = fit_spot(C, im[box], fl[box], va[box], x0, y0, X, Y, near)
        if r:
            out.append((i, lam, bw, r[0], r[1], mjd, det, r[2], r[3], r[4]))
    return out


def extract(t):
    """t: dict with name, gaia_id, ra, dec, ref_epoch, pmra, pmdec (strings allowed).

    Returns dict(rows, nimg, nerr, nblank, ncircle); raises Failure with a reason."""
    t = dict(t)
    for k, d in (("ra", None), ("dec", None), ("ref_epoch", 2016.0), ("pmra", 0.), ("pmdec", 0.)):
        t[k] = num(t.get(k), d)
    ra, dec = move(t["ra"], t["dec"], t["pmra"], t["pmdec"], 2016.0 - t["ref_epoch"])
    try:
        nb = neighbours(ra, dec)
        images = ext.images(*move(t["ra"], t["dec"], t["pmra"], t["pmdec"], 2025.5 - t["ref_epoch"]))
    except Exception as e:
        raise Failure(f"catalogue query: {type(e).__name__}: {str(e)[:80]}")
    if not images:
        raise Failure("no SPHEREx exposures listed")
    a, d = move(ra, dec, t["pmra"], t["pmdec"], 9.5)
    spots, ncircle = blank_spots(t, a, d, nb)
    errors = []

    def one(x):
        for attempt in (0, 1):
            try:
                return exposure(t, nb, spots, x)
            except Exception as e:
                if attempt:
                    errors.append(type(e).__name__)
        return []

    with ThreadPoolExecutor(THREADS) as ex:
        rows = [r for out in ex.map(one, images) for r in out]
    if len(errors) > 0.1 * len(images):
        raise Failure(f"{len(errors)} of {len(images)} exposures failed ({errors[0]})")
    rows = np.array(sorted(rows, key=lambda r: (r[0], r[5], r[1])), float)
    if len(rows) == 0 or (rows[:, 0] == 0).sum() < 60:
        raise Failure("fewer than 60 usable target exposures")
    return dict(rows=rows, nimg=len(images), nerr=len(errors), nblank=len(spots), ncircle=ncircle)


def read_list(name):
    with open(os.path.join(HERE, "lists", f"{name}.csv")) as f:
        return list(csv.DictReader(f))


def pack(res):
    """Compressed npz bytes of an extraction result."""
    b = io.BytesIO()
    np.savez_compressed(b, rows=res["rows"].astype(np.float32),
                        meta=[res[k] for k in ("nimg", "nerr", "nblank", "ncircle")])
    return b.getvalue()


def load_rows(path_or_bytes):
    f = io.BytesIO(path_or_bytes) if isinstance(path_or_bytes, bytes) else path_or_bytes
    return np.load(f)["rows"].astype(float)


if __name__ == "__main__":
    t = read_list(sys.argv[1])[int(sys.argv[2])]
    r = extract(t)
    open(sys.argv[3], "wb").write(pack(r))
    print({k: r[k] for k in ("nimg", "nerr", "nblank", "ncircle")}, "rows", len(r["rows"]))
