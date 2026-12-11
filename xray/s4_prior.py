"""Step 4 (after-check): prior art for every raw candidate. Verdicts: NEW / KNOWN / UNVERIFIED (a service failed and nothing found).
usage: python s4_prior.py <candidates_raw.csv> <zvar_out.csv or -> <out_dir>   -> candidates_checked.csv"""
import io, os, sys, time, json
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import common as C
import prior_art as PA   # repo module: VizieR cone with two mirrors

CATS = {"VSX": "B/vsx/vsx", "RitterKolb": "B/cb/cbdata", "Milliquas": "VII/294", "Inight2023": "J/MNRAS/525/3597/tablea1", "Inight2025": "J/MNRAS/536/1057/table1",
        "GaiaDR3_vari": "I/358/vclassre", "ZTF_Chen2020": "J/ApJS/249/18/table2", "ASASSN": "II/366/catv2021", "CRTS": "J/ApJS/213/9",
        "ATLAS": "J/AJ/156/241/table4", "ZTF_ML_Arevalo2026": "J/A+A/705/A247"}
CV_FAMILY = ("CV*", "DN*", "AM*", "NL*", "No*", "CV?", "Nv?", "XB*", "LXB", "HXB", "Pec", "WD*", "WD?", "bC*", "Psr", "SN*", "Sy*")
XNAME = ("1eRASS", "eRASS", "2RXS", "1RXS", "XMMSL", "[", "1SXPS", "4XMM", "2XMM", "3XMM", "RX J", "1RXP", "Gaia", "2MASS", "WISE", "GALEX", "SDSS", "PS1", "UCAC", "GSC", "TIC", "LAMOST", "USNO", "NSC", "Cl*")


def vizier(src, ra, dec):
    try:
        d = PA.cone(src, ra, dec, 3.0); return len(d), None
    except Exception as ex:
        return 0, str(ex)[:80]


def simbad(ra, dec):
    q = (f"SELECT b.main_id, b.otype, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra},{dec}))*3600 AS sep FROM basic AS b "
         f"WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra},{dec},{5/3600}))=1")
    for k in range(3):
        for url in ("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"):
            try:
                x = requests.get(url, timeout=90, params=dict(request="doQuery", lang="adql", format="json", query=q))
                if x.status_code == 200:
                    j = x.json(); return [dict(zip([c["name"] for c in j["metadata"]], r)) for r in j["data"]], None
            except Exception: pass
        time.sleep(3)
    return [], "simbad_unreachable"


def one(r):
    out = dict(source_id=int(r.source_id)); fails = []; hits = []
    for name, src in CATS.items():
        n, err = vizier(src, r.ra, r.dec); out[f"vz_{name}"] = n
        if err: fails.append(name)
        elif n: hits.append(name)
    sb, err = simbad(r.ra, r.dec)
    if err: fails.append("SIMBAD")
    sb = [s for s in sb if not str(s["main_id"]).strip().startswith(XNAME) and str(s["main_id"]).strip() != ""]
    out["simbad"] = ";".join(f"{s['main_id'].strip()}|{s['otype']}|{s['sep']:.1f}" for s in sb)
    out["simbad_cv_family"] = any(str(s["otype"]).strip() in CV_FAMILY for s in sb)
    out["simbad_variable"] = any(str(s["otype"]).strip().endswith("*") and str(s["otype"]).strip() not in ("*", "**", "*iC", "*iN", "*in") for s in sb)
    out["hits"] = ";".join(hits); out["failed_services"] = ";".join(fails)
    return out


def dr4_tables(ids3):
    """Gaia DR4 variability tables (ARI TAP) for the DR4 counterparts: any row = Gaia already classified/measured the variability."""
    import s3_lc as L
    m = L.dr4_ids(ids3)
    if not m: return {}, "dr4_neighbourhood_failed"
    inv = {v: k for k, v in m.items()}; res = {}
    for t in ["vari_short_timescale", "vari_rotation_modulation", "vari_eclipsing_binary", "vari_compact_companion", "vari_summary"]:
        x = L.tap(f"SELECT source_id FROM gaiadr4.{t} WHERE source_id IN ({','.join(map(str, m.values()))})")
        if x is None: return res, f"dr4_table_failed:{t}"
        for s in x.source_id: res.setdefault(inv[int(s)], []).append(t)
    return res, None


if __name__ == "__main__":
    R = pd.read_csv(sys.argv[1]); zf = sys.argv[2]; out = sys.argv[3]
    with ThreadPoolExecutor(6) as ex: rows = list(ex.map(one, R.itertuples()))
    P = pd.DataFrame(rows)
    d4, e4 = dr4_tables([int(s) for s in R.source_id]); P["dr4_vari_tables"] = P.source_id.map(lambda s: ";".join(d4.get(s, [])))
    P["dr4_service"] = e4 or "ok"
    if zf != "-" and os.path.exists(zf):
        Z = pd.read_csv(zf); zm = Z.groupby("source_id").match.apply(lambda x: bool(x.fillna(False).any())); zn = Z.groupby("source_id").zvar_period_d.apply(lambda x: x.notna().any())
        P["zvar_period_match"] = P.source_id.map(zm).fillna(False); P["zvar_has_periods"] = P.source_id.map(zn).fillna(False); P["zvar_service"] = "ok"
    else:
        P["zvar_period_match"] = False; P["zvar_has_periods"] = False; P["zvar_service"] = "not_run"
    def verdict(r):
        known = bool(r.hits) or r.simbad_cv_family or r.simbad_variable or r.zvar_period_match or bool(r.dr4_vari_tables)
        failed = bool(r.failed_services) or r.dr4_service != "ok" or r.zvar_service != "ok"
        return C.verdict_from_evidence(int(known), failed, False)
    P["verdict"] = P.apply(verdict, axis=1)
    def evidence(r):
        e = []
        if r.hits: e.append("catalogues:" + r.hits)
        if r.simbad: e.append("SIMBAD:" + r.simbad)
        if r.dr4_vari_tables: e.append("GaiaDR4:" + r.dr4_vari_tables)
        if r.zvar_period_match: e.append("ZVAR period match")
        if r.failed_services: e.append("FAILED:" + r.failed_services)
        return " | ".join(e) or "no prior art found in " + ",".join(CATS) + ",SIMBAD,GaiaDR4,ZVAR"
    P["evidence"] = P.apply(evidence, axis=1)
    X = R.merge(P, on="source_id"); X.to_csv(os.path.join(out, "candidates_checked.csv"), index=False)
    print(X.verdict.value_counts().to_dict())
