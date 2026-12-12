"""Shared helpers for the century search: catalogue access (Gaia TAP, VizieR), DASCH reuse, constants.
The DASCH API client, light-curve cleaning cuts and series table are imported read-only from ../dasch (not edited here)."""
import io, os, sys, time
import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DASCH = os.path.normpath(os.path.join(HERE, "..", "dasch"))
if DASCH not in sys.path: sys.path.insert(0, DASCH)
import analysis as an                     # noqa: E402  (frozen cuts and helpers of the DASCH search)
from dasch_api import Client, ConeTooBig  # noqa: E402,F401
from catalogs import gaia_v               # noqa: E402

TAPS = ["https://gea.esac.esa.int/tap-server/tap/sync", "https://gaia.ari.uni-heidelberg.de/tap/sync"]
VIZ = ["https://vizier.cds.unistra.fr/viz-bin/asu-tsv", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
       "https://vizier.idia.ac.za/viz-bin/asu-tsv"]
UA = {"User-Agent": "searchchev-century/1.0 (academic research; polite sequential client)"}

# epoch blocks: the Menzel gap (1953-1969) is its own block, so no fit ever bridges it with a single zero point
GAP_LO, GAP_HI = 1953.0, 1969.5
KIC8462852 = dict(name="KIC8462852", ra=301.564392, dec=44.456875, mag=11.70)


def retry(fn, tries=5, d=3.0):
    for k in range(tries):
        try:
            return fn()
        except Exception:
            if k == tries - 1: raise
            time.sleep(d); d *= 2


MAXREC = 200000


TAPVIZ = ["https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"]


def tap(query, services=TAPS, timeout=300, maxrec=None):
    """Synchronous ADQL query, ESA archive first, ARI mirror second. Returns a DataFrame (may be empty)."""
    last = None
    for url in services:
        try:
            def go():
                r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query,
                                             "MAXREC": str(maxrec or MAXREC)},
                                  timeout=timeout, headers=UA)
                r.raise_for_status()
                if not r.text.strip() or r.text.lstrip().startswith("<"): raise ValueError("non-CSV answer " + r.text[:200])
                d = pd.read_csv(io.StringIO(r.text))
                if len(d) >= (maxrec or MAXREC): raise ValueError(f"TAP answer truncated at {len(d)} rows")
                return d
            return retry(go, tries=4, d=20.0)
        except Exception as e:
            last = e; print("TAP", url, "failed:", repr(e)[:300], flush=True)
    raise RuntimeError(f"TAP failed on all services: {last!r}")


def vizier(source, constraints=None, out="**", maxrec=2_000_000, timeout=600, allow_empty=False):
    """VizieR asu-tsv download (all mirrors tried). Returns a DataFrame with VizieR's column names."""
    params = {"-source": source, "-out.max": "unlimited", "-out.add": "_RAJ,_DEJ", "-oc.form": "dec"}
    if out == "**": params["-out.all"] = ""
    else: params["-out"] = out
    params.update(constraints or {})
    last = []
    for url in VIZ:
        try:
            r = requests.get(url, params=params, timeout=timeout, headers=UA)
            r.raise_for_status()
            lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
            if allow_empty and not lines and "#Column" in r.text and "#***" not in r.text:
                return pd.DataFrame()
            if len(lines) < 3 or "\t" not in lines[0]:
                msg = [l for l in r.text.splitlines() if l.startswith("#***") or "rror" in l or "QUERY_STATUS" in l]
                raise ValueError(f"no table ({len(r.text)} bytes): " + " | ".join(msg)[:600] + " || tail: " + r.text[-300:])
            dash = [i for i, l in enumerate(lines) if i >= 2 and set(l.replace("\t", "")) <= {"-", " "} and l.strip()]
            if not dash: raise ValueError("no dashes line: " + lines[0][:200])
            blocks = []                                         # one block per table: header, units, dashes, rows
            for j, i in enumerate(dash):
                end = dash[j + 1] - 2 if j + 1 < len(dash) else len(lines)
                head = [h.strip() for h in lines[i - 2].split("\t")]
                rows = [(r + [""] * len(head))[:len(head)] for r in (l.split("\t") for l in lines[i + 1:end])]
                blocks.append(pd.DataFrame(rows, columns=head))
            if len(blocks) > 1: print(f"VizieR {source}: {len(blocks)} tables, using the largest", flush=True)
            df = max(blocks, key=len)
            for c in df.columns:
                v = pd.to_numeric(df[c].str.strip(), errors="coerce")
                if v.notna().mean() > 0.9: df[c] = v
                else: df[c] = df[c].str.strip()
            return df
        except Exception as e:
            last.append(f"{url}: {e!r}")
    raise RuntimeError(f"VizieR failed for {source}: " + "\n".join(last))


def col(df, *names):
    """First column whose name matches one of names (case-insensitive)."""
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n.lower() in low: return low[n.lower()]
    raise KeyError(f"none of {names} in {list(df.columns)}")


def b_from_gaia(g, bp_rp):
    """Approximate Johnson B from Gaia G and BP-RP (same relation as dasch/run_shard.mag_consistent); used only for matching."""
    c = np.clip(np.asarray(bp_rp, float), -0.3, 3.0)
    return gaia_v(g, c) + np.clip(0.78 * c, -0.2, 1.9)


def yr(jd):
    return an.jd2yr(jd)
