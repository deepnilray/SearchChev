"""Polite, sequential client for the DASCH DR7 public web API (https://api.starglass.cfa.harvard.edu/public/).
Endpoints (taken from the daschlab source): querycat, lightcurve, queryexps. Cones above ~2400 arcsec time out (29 s gateway)."""
import time, json, sys
import numpy as np
import requests

BASE = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"

# lightcurve columns kept (everything else is dropped to keep files small)
LC_COLS = ["date_jd", "series", "plate_number", "mosaic_number", "solution_number", "limiting_mag_local",
           "magcal_magdep", "magcal_magdep_rms", "magcal_local", "aflags", "bflags", "reject_flag",
           "gsc_bin_index", "sextractor_number", "ellipticity", "plate_center_dist_deg", "fwhm_pix",
           "x_image", "y_image"]


class ConeTooBig(Exception):
    pass


class Client:
    def __init__(self, min_interval=0.0, verbose=False):
        self.s = requests.Session()
        self.s.headers["User-Agent"] = "searchchev-dasch/1.0 (academic variability search; polite sequential client)"
        self.min_interval = min_interval
        self._last = 0.0
        self.n_calls = 0; self.n_retries = 0; self.t_api = 0.0
        self.verbose = verbose

    def _post(self, ep, payload, timeout=90, tries=6):
        delay = 2.0
        for k in range(tries):
            wait = self.min_interval - (time.time() - self._last)
            if wait > 0: time.sleep(wait)
            t = time.time()
            try:
                r = self.s.post(BASE + ep, json=payload, timeout=timeout)
                self._last = time.time(); self.t_api += self._last - t; self.n_calls += 1
                if r.status_code == 200:
                    d = r.json()
                    if isinstance(d, list): return d
                    err = str(d)
                else:
                    err = f"HTTP {r.status_code} {r.text[:120]}"
                if r.status_code == 504 or "timed out" in r.text[:200]:
                    raise ConeTooBig(err)
                if r.status_code == 400:   # bad request: do not hammer
                    raise ValueError(err)
            except ConeTooBig:
                raise
            except (requests.RequestException, json.JSONDecodeError) as e:
                self._last = time.time(); err = repr(e)
            self.n_retries += 1
            if self.verbose: print("retry", ep, err, file=sys.stderr)
            time.sleep(delay); delay = min(delay * 2, 120)
        raise RuntimeError(f"{ep} failed after {tries} tries: {err}")

    @staticmethod
    def _table(lines):
        head = lines[0].split(",")
        return head, [l.split(",") for l in lines[1:]]

    def querycat(self, ra, dec, radius_arcsec, refcat="apass"):
        head, rows = self._table(self._post("querycat", dict(refcat=refcat, ra_deg=float(ra), dec_deg=float(dec),
                                                            radius_arcsec=float(radius_arcsec))))
        return [dict(zip(head, r)) for r in rows]

    def queryexps(self, ra, dec):
        head, rows = self._table(self._post("queryexps", dict(ra_deg=float(ra), dec_deg=float(dec)), timeout=120))
        return [dict(zip(head, r)) for r in rows]

    def lightcurve(self, gsc_bin_index, ref_number, refcat="apass"):
        """Return dict of numpy arrays (LC_COLS); NaN for blanks."""
        lines = self._post("lightcurve", dict(refcat=refcat, gsc_bin_index=int(gsc_bin_index), ref_number=int(ref_number)),
                           timeout=120)
        return parse_lc(lines)


def parse_lc(lines):
    head = lines[0].split(",")
    idx = {c: head.index(c) for c in LC_COLS}
    n = len(lines) - 1
    out = {}
    cols = [[] for _ in LC_COLS]
    for ln in lines[1:]:
        p = ln.split(",")
        for j, c in enumerate(LC_COLS):
            cols[j].append(p[idx[c]])
    for c, v in zip(LC_COLS, cols):
        if c == "series":
            out[c] = np.array(v, dtype="U8")
        else:
            a = np.array([x if x != "" else "nan" for x in v], dtype=float) if n else np.array([], float)
            out[c] = a
    return out
