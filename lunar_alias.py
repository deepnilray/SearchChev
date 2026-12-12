"""Lunar-alias cut, added to every SearchChev frozen detector on 12 Dec 2026 at Deepnil's request (logged as a deviation
in each channel's FROZEN.md / EXHAUSTIVE.md).  A period is rejected if it lies within TOL (0.5%) of the lunar-synodic
alias of one day (1 / (1 - 1/29.530589 d) = 1.03505 d) or of the lunar month (29.530589 d), or of a harmonic of either
(P/n and n*P for n = 2, 3).  Motivation: the 4 UNVERIFIED hits of the DR4 real-sky search all sat at P = 1.0350-1.0351 d."""
LUNAR = 29.530589
BASES = (1.0 / (1.0 - 1.0 / LUNAR), LUNAR)
HARMONICS = (1, 2, 3)
TOL = 0.005
ALIASES = tuple(sorted({b * k for b in BASES for k in HARMONICS} | {b / k for b in BASES for k in HARMONICS}))


def lunar_alias(period):
    """True if `period` (days) is within TOL of a lunar alias or one of its harmonics. Non-finite or <= 0 gives False."""
    try:
        p = float(period)
    except (TypeError, ValueError):
        return False
    if not (p > 0) or p != p or p == float("inf"):
        return False
    return any(abs(p - a) / a < TOL for a in ALIASES)
