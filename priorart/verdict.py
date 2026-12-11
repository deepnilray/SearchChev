"""Verdict logic for the prior-art checker (pure functions; no network).

A source result is a dict {"status": "OK" | "ERROR", "error": str, "hits": [Hit, ...]}.
A Hit is a dict with
    name        text shown in the output (catalogue name, object name, class ...)
    periods     list of floats, days (empty for a flag-only entry)
    period_unparsed  True if the entry has a period column that could not be turned into days
    sep         separation in arcsec (None if unknown)
    needs_match True for a far entry (e.g. VSX 5-30 arcsec) that only counts if a period matches ours
    note        free text

Verdicts (QUALITY.md item 6):
  KNOWN_PERIOD         some published period is within TOL of ours, or of 0.5x / 2x of ours
  KNOWN_OTHER_PERIOD   a period is published but matches none of those (or could not be read): needs a human look
  UNVERIFIED           no period found but at least one source failed after retries: never counted as new
  NEW_FLAG_ONLY        every source answered, no period is published, but VSX, SIMBAD, ALeRCE or SNAD lists the star as
                       variable (a flag-only entry): not counted as new
  NEW                  every source answered, no period is published anywhere and none of those four lists it;
                       other flag-only entries (e.g. Gaia flags) are listed
Priority KNOWN_PERIOD > KNOWN_OTHER_PERIOD > UNVERIFIED > NEW_FLAG_ONLY > NEW.
Separately, vsx_known is True when any VSX entry (live API or VizieR copy) lies within VSX_KNOWN_ARCSEC of the star,
whatever its period: such a star counts as known for VSX submissions. A failed source cannot turn a known star into a new one,
so it only matters when nothing else was found.
"""
TOL = 0.02
FACTORS = (0.5, 1.0, 2.0)

NEW, KNOWN_PERIOD, KNOWN_OTHER_PERIOD, UNVERIFIED = "NEW", "KNOWN_PERIOD", "KNOWN_OTHER_PERIOD", "UNVERIFIED"
NEW_FLAG_ONLY = "NEW_FLAG_ONLY"
FLAG_SOURCES = ("vsx", "simbad", "alerce", "snad")   # source keys (case ignored, optional "viz_" prefix) whose flag entries block NEW
VSX_KNOWN_ARCSEC = 5.0


def _base(src):
    s = str(src).lower()
    return s[4:] if s.startswith("viz_") else s


def is_flag_source(src):
    return _base(src).startswith(FLAG_SOURCES)


def is_vsx_source(src):
    return _base(src).startswith("vsx")


def _sep_within(sep, r):
    try:
        sep = float(sep)
    except (TypeError, ValueError):
        return False
    return sep == sep and 0 <= sep <= r


def period_matches(p, ours, tol=TOL):
    """True if period p (d) is within tol (fractional) of ours at factor 0.5, 1 or 2. The test is on p / (k * ours)."""
    if p is None or ours is None:
        return False
    try:
        p, ours = float(p), float(ours)
    except (TypeError, ValueError):
        return False
    if not (p > 0 and ours > 0) or p != p or ours != ours or p == float("inf"):
        return False
    return any(abs(p / (k * ours) - 1.0) <= tol + 1e-9 for k in FACTORS)


def hit_matches(hit, ours, tol=TOL):
    return any(period_matches(p, ours, tol) for p in hit.get("periods") or [])


def classify_hit(hit, ours, tol=TOL):
    """'match' | 'other' | 'flag' | 'ignored' for one hit."""
    periods = [p for p in (hit.get("periods") or []) if p is not None]
    if hit_matches(hit, ours, tol):
        return "match"
    if hit.get("needs_match"):
        return "ignored"            # far entry whose period does not match: listed in the output, not used for the verdict
    if periods or hit.get("period_unparsed"):
        return "other"
    return "flag"


def verdict(ours, results, tol=TOL):
    """results: {source: {"status","error","hits"}} -> dict(verdict, matched, other, flags, errors, variability_flags,
    vsx_known). variability_flags: the flag-only entries from VSX, SIMBAD, ALeRCE or SNAD."""
    matched, other, flags, errors, var_flags = [], [], [], [], []
    vsx_known = False
    for src, res in results.items():
        if res.get("status") != "OK":
            errors.append(src)
        for h in res.get("hits") or []:
            if is_vsx_source(src) and _sep_within(h.get("sep"), VSX_KNOWN_ARCSEC):
                vsx_known = True
            c = classify_hit(h, ours, tol)
            tag = f"{src}:{h.get('name', '')}"
            if c == "match":
                matched.append(tag)
            elif c == "other":
                other.append(tag)
            elif c == "flag":
                flags.append(tag)
                if is_flag_source(src):
                    var_flags.append(tag)
    if matched:
        v = KNOWN_PERIOD
    elif other:
        v = KNOWN_OTHER_PERIOD
    elif errors:
        v = UNVERIFIED
    elif var_flags:
        v = NEW_FLAG_ONLY
    else:
        v = NEW
    return dict(verdict=v, matched=matched, other=other, flags=flags, errors=errors, variability_flags=var_flags, vsx_known=vsx_known)
