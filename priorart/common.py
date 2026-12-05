"""Shared helpers for the prior-art checker: HTTP with retries, unit conversion, VizieR response parsing.
Everything here is pure or network-light so that it can be unit-tested."""
import math
import re
import time

import requests

UA = {"User-Agent": "searchchev-priorart/1.0 (research prior-art check)"}


def http(method, url, tries=4, backoff=4.0, timeout=120, ok=(200,), **kw):
    """requests with retries. Returns the response; raises the last problem after `tries` attempts."""
    err = None
    headers = {**UA, **kw.pop("headers", {})}
    for k in range(tries):
        try:
            r = requests.request(method, url, timeout=timeout, headers=headers, **kw)
            if r.status_code in ok:
                return r
            err = RuntimeError(f"HTTP {r.status_code} from {url[:80]}: {r.text[:120]!r}")
        except Exception as e:  # network error, timeout
            err = e
        time.sleep(backoff * (k + 1))
    raise err


# ---------------------------------------------------------------- units
_PERIOD_UNITS = {"d": 1.0, "day": 1.0, "days": 1.0, "h": 1 / 24, "hr": 1 / 24, "hour": 1 / 24, "hours": 1 / 24,
                 "min": 1 / 1440, "s": 1 / 86400, "sec": 1 / 86400, "yr": 365.25, "a": 365.25, "year": 365.25}
_FREQ_UNITS = {"1/d": 1.0, "d-1": 1.0, "d**-1": 1.0, "d^-1": 1.0, "c/d": 1.0, "1/day": 1.0, "cycles/d": 1.0,
               "1/h": 24.0, "h-1": 24.0, "c/h": 24.0, "1/s": 86400.0, "s-1": 86400.0, "hz": 86400.0,
               "uhz": 86400.0e-6, "mhz": 86400.0e-3}


def norm_unit(u):
    return re.sub(r"[\s\[\]\"']", "", str(u or "")).lower()


def to_float(v):
    """Leading float of a table cell ('0.0570 ', '>1.5', '{0.1,0.2}' -> 0.1); None if there is none."""
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return None if (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else float(v)
    m = re.search(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", str(v))
    return float(m.group(0)) if m else None


def all_floats(v):
    """Every float in a cell (array columns come as '{a,b}' or '[a b]')."""
    if v is None:
        return []
    if isinstance(v, (int, float)):
        f = to_float(v)
        return [] if f is None else [f]
    return [float(x) for x in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", str(v))]


def value_to_days(value, unit, kind):
    """kind 'period' or 'freq'. Returns list of periods in days; raises ValueError if the unit is unusable
    (blank or unknown), so the caller can mark the entry 'period unparsed' instead of guessing."""
    u = norm_unit(unit)
    fl = [x for x in all_floats(value) if x > 0 and math.isfinite(x)]
    if not fl:
        return []
    if kind == "period":
        if u not in _PERIOD_UNITS:
            raise ValueError(f"unknown period unit {unit!r}")
        return [x * _PERIOD_UNITS[u] for x in fl]
    if u not in _FREQ_UNITS:
        raise ValueError(f"unknown frequency unit {unit!r}")
    return [1.0 / (x * _FREQ_UNITS[u]) for x in fl]


def sep_arcsec(ra1, dec1, ra2, dec2):
    d2r = math.pi / 180
    a = math.sin((dec2 - dec1) * d2r / 2) ** 2 + math.cos(dec1 * d2r) * math.cos(dec2 * d2r) * math.sin((ra2 - ra1) * d2r / 2) ** 2
    return 3600 * 2 * math.asin(min(1.0, math.sqrt(a))) / d2r


# ---------------------------------------------------------------- VizieR asu-tsv parsing
def parse_vizier_tsv(text):
    """Parse an asu-tsv response (possibly several tables) into
    [{"columns": [...], "units": [...], "rows": [{col: str}, ...]}]. Table = header line, unit line, dashes line, rows,
    delimited by blank or '#' lines."""
    groups, cur = [], []
    for l in text.splitlines():
        if not l.strip() or l.startswith("#"):
            if cur:
                groups.append(cur)
                cur = []
        else:
            cur.append(l)
    if cur:
        groups.append(cur)
    tables = []
    for g in groups:
        if len(g) >= 3 and re.fullmatch(r"[-\t ]+", g[2]):
            cols = g[0].split("\t")
            units = g[1].split("\t")
            units += [""] * (len(cols) - len(units))
            rows = []
            for l in g[3:]:
                v = l.split("\t")
                v += [""] * (len(cols) - len(v))
                rows.append(dict(zip(cols, v)))
            tables.append(dict(columns=cols, units=[u.strip() for u in units], rows=rows))
    return tables


def vizier_response_ok(text):
    """True for a normal VizieR answer (also when it has no rows). Errors ('Table or Catalog not found', DBMS errors,
    overloaded server pages) give False."""
    if "#Coosys" not in text and "#RESOURCE=" not in text:
        return False
    if re.search(r"#INFO\s+Error=", text) or "QUERY_STATUS=ERROR" in text or "DBMS Error" in text:
        return False
    return True


# generic period-column recogniser for catalogues without a hand-written column list
_GENERIC_NAME = re.compile(r"^(per|period|porb|prot|pper|p_?orb|p_?rot|pvar|pbest|freq|frequency|f1|orb\.per)[\w\-.]*$", re.I)
_GENERIC_EXCL = re.compile(r"^(e_|u_|l_|n_|f_)|err|prob|fap|amp|phase|snr|sig", re.I)


def generic_period_columns(columns, units):
    """[(column, kind)] for columns that look like a period or frequency AND have a time/frequency unit.
    A period-like name with a blank or odd unit is returned with kind 'unparsed' so that the caller flags it."""
    out = []
    for c, u in zip(columns, units):
        if not _GENERIC_NAME.match(c) or _GENERIC_EXCL.search(c):
            continue
        nu = norm_unit(u)
        if nu in _PERIOD_UNITS:
            out.append((c, "period"))
        elif nu in _FREQ_UNITS:
            out.append((c, "freq"))
        else:
            out.append((c, "unparsed"))
    return out


def extract_periods(table, row, pcols):
    """Periods (days) for one table row from [(column, kind)] -> (periods, unparsed_flag, note)."""
    periods, unparsed, notes = [], False, []
    for col, kind in pcols:
        if col not in table["columns"]:
            unparsed = True
            notes.append(f"column {col} missing")
            continue
        val = row.get(col, "")
        if not str(val).strip():
            continue
        unit = table["units"][table["columns"].index(col)]
        if kind == "unparsed":
            if all_floats(val):
                unparsed = True
                notes.append(f"{col}={val.strip()} unit {unit!r}")
            continue
        try:
            periods += value_to_days(val, unit, kind)
        except ValueError as e:
            unparsed = True
            notes.append(f"{col}={val.strip()}: {e}")
    return periods, unparsed, "; ".join(notes)
