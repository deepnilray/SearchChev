"""Round 2 detection rule, frozen before any lists/fresh_* spectrum was opened."""
SN_MIN, V_MIN, V_HALF, S_MIN = 3.0, 2.2, 1.5, 50.0


def channels(r):
    if not r.get("ok") or r["sn"] < SN_MIN:
        return []
    out = []
    if r["V"] > V_MIN and min(r["V_half"]) > V_HALF:
        out.append("flicker")
    if r["S"] > S_MIN and r["half_agree"]:
        out.append("humps")
    return out
