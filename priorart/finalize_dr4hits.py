"""Combine the checks of the DR4 search hits into priorart/dr4hits_checked.csv (AFTER file; seal before commit).
Inputs (plaintext, decrypted beforehand): priorart/dr4hits_raw.csv, priorart/out_dr4hits.csv (run_check.py),
zvar/out_dr4hits.csv (zvar.yml, 10 arcsec), priorart/dr4lc_dr4hits.csv (dr4lc.yml).
Rules: neighbour-test rejections get verdict REJECTED_NEIGHBOUR. Otherwise the run_check verdict, then
  - zvar.yml: a period within 1% of ours (x0.5, x1, x2) -> KNOWN_PERIOD; any other ZVAR period -> at least
    KNOWN_OTHER_PERIOD; output missing for the star -> UNVERIFIED unless already KNOWN_*;
  - dr4lc.yml: output missing for the star -> UNVERIFIED unless already KNOWN_*; its result (whether Gaia DR4's own
    G light curve shows our period) is reported, it is not prior art.
usage: python priorart/finalize_dr4hits.py"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RANK = {"KNOWN_PERIOD": 0, "KNOWN_OTHER_PERIOD": 1, "UNVERIFIED": 2, "NEW_FLAG_ONLY": 3, "NEW": 4}


def worst(v, floor):
    """The higher-priority of two verdicts (KNOWN_PERIOD > KNOWN_OTHER_PERIOD > UNVERIFIED > NEW_FLAG_ONLY > NEW)."""
    return v if RANK[v] <= RANK[floor] else floor


def main():
    raw = pd.read_csv(os.path.join(HERE, "dr4hits_raw.csv"), dtype={"dr4_source_id": str, "dr3_source_id": str})
    out = pd.read_csv(os.path.join(HERE, "out_dr4hits.csv"), dtype={"source_id": str, "dr4_source_id": str})
    zp, lp = os.path.join(ROOT, "zvar", "out_dr4hits.csv"), os.path.join(HERE, "dr4lc_dr4hits.csv")
    Z = pd.read_csv(zp, dtype={"source_id": str}) if os.path.exists(zp) else None
    L = pd.read_csv(lp, dtype={"source_id": str}) if os.path.exists(lp) else None
    rows = []
    for r in raw.to_dict("records"):
        o = dict(dr4_source_id=r["dr4_source_id"], dr3_source_id=r["dr3_source_id"], has_dr3=r["has_dr3"],
                 ra=r["ra"], dec=r["dec"], period_d=r["period"], G=r.get("G"), auto_grade=r.get("auto_grade"),
                 amp=r.get("amp"), run_id=r["run_id"], dossier=r["dossier"], neighbour_tested=r["prefix_run"],
                 dr4_variable_neighbours=r.get("dr4_variable_neighbours"))
        if r["neighbour_reject"]:
            o["verdict"] = "REJECTED_NEIGHBOUR"
            rows.append(o)
            continue
        m = out[out.dr4_source_id == r["dr4_source_id"]]
        if len(m) != 1:
            sys.exit(f"run_check output has {len(m)} rows for a hit")
        m = m.iloc[0]
        sid = m.source_id
        v = m.verdict
        o.update(checker_verdict=v, matched_sources=m.matched_sources, other_period_sources=m.other_period_sources,
                 flag_only_entries=m.flag_only_entries, failed_sources=m.failed_sources, vsx_within_5as=m.vsx_within_5as)
        z = Z[Z.source_id == sid] if Z is not None else None
        if z is None or not len(z):
            o["zvar_yml"] = "MISSING"
            v = worst(v, "UNVERIFIED")
        else:
            per = z.zvar_period_d.dropna() if "zvar_period_d" in z else pd.Series(dtype=float)
            match = bool(z["match"].fillna(False).astype(bool).any()) if "match" in z else False
            o["zvar_yml"] = "match" if match else ("other_period" if len(per) else "no_period")
            o["zvar_periods_d"] = ";".join(f"{p:.6g}" for p in per.unique()[:6])
            if match:
                v = "KNOWN_PERIOD"
            elif len(per):
                v = worst(v, "KNOWN_OTHER_PERIOD")
        l = L[L.source_id == sid] if L is not None else None
        if l is None or not len(l):
            o["dr4lc"] = "MISSING"
            v = worst(v, "UNVERIFIED")
        else:
            l = l.iloc[0]
            o["dr4lc_n_epochs"] = l.get("n_epochs")
            o["dr4lc_fap"] = l.get("fap")
            o["dr4lc"] = ("shows_period" if str(l.get("gaia_dr4_shows_period")) == "True"
                          else ("too_few_epochs" if pd.isna(l.get("fap")) else "no_period"))
        o["verdict"] = v
        rows.append(o)
    C = pd.DataFrame(rows)
    C = C[["verdict"] + [c for c in C.columns if c != "verdict"]]
    C.to_csv(os.path.join(HERE, "dr4hits_checked.csv"), index=False)
    print(C.verdict.value_counts().to_string())


if __name__ == "__main__":
    main()
