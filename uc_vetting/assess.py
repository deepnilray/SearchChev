"""assess.py - apply the SearchChev vetting rules to the 38 uc_wd.py candidates and write candidates_vetted.csv.
Inputs: candidates_raw.csv, lc_checks.csv, comb.csv, catalogue.json."""
import json, math
import numpy as np, pandas as pd
C = pd.read_csv("candidates_raw.csv"); L = pd.read_csv("lc_checks.csv"); K = pd.read_csv("comb.csv")
cat = {o["source_id"]: o for o in json.load(open("catalogue.json"))}
rows = []
for c in C.itertuples():
    o = cat[c.source_id]; f0 = 1440 / c.period_min; fails, notes = [], []
    # --- light curves
    k = K[K.source_id == c.source_id]
    lk = L[L.source_id == c.source_id].set_index(["band", "field", "rcid"])
    def row(r):
        l = lk.loc[[(r.band, r.field, r.rcid)]]
        return l.iloc[int(np.argmin(abs(l.f_meas.values - r.f_det)))]
    def dominated(r):          # a stronger peak elsewhere (not the 1 c/d systematics) => f0 is not the main signal
        l = row(r)
        sysf = abs(l.f_top_all - round(l.f_top_all)) < 0.02 and l.f_top_all < 4
        return (l.p_top_all > 1.2 * r.p_det and not sysf), l.f_top_all
    k = k.assign(dom=[dominated(r)[0] for r in k.itertuples()], ftop=[dominated(r)[1] for r in k.itertuples()],
                 top=[bool(row(r).top_in_band) for r in k.itertuples()])
    clean = k[((k.comb_best_n == 0) | (k.ratio < 1.1)) & k.top & ~k.dom]
    if k.dom.sum() and k.dom.sum() >= len(k) / 2:
        fb = k[k.dom].ftop.median()
        fails.append(f"sampling alias: a stronger peak at {fb:.4f} c/d (P={1440/fb:.1f} min) dominates {int(k.dom.sum())}/{len(k)} LCs")
    alias = k[(k.ratio >= 1.5) & (k.comb_best_f < 24)]
    if len(alias) and len(alias) >= len(k) / 2:
        fb = alias.comb_best_f.median()
        fails.append(f"|f-n| alias: strongest member of the f0+n comb is {fb:.4f} c/d (P={1440/fb:.1f} min) in {len(alias)}/{len(k)} LCs")
    if len(clean) < 2:
        fails.append(f"period in {len(clean)} clean light curve(s) only (need 2 with log FAP<-3)")
    fr = abs(f0 - round(f0))
    if fr < 0.01:
        fails.append(f"near-integer frequency ({f0:.4f} c/d)")
    dl = L[(L.source_id == c.source_id) & (L.logfap < -3)]
    kdet = sorted(set(dl.k))
    P_true = c.period_min * (2 if kdet == [0.5] else 1)
    # --- Gaia
    G = o.get("phot_g_mean_mag") or c.G
    bright = [n for n in o.get("neighbours", []) if n["phot_g_mean_mag"] == n["phot_g_mean_mag"] and n["phot_g_mean_mag"] < G + 1]
    if bright:
        fails.append("Gaia neighbour within 8\" brighter than G+1: " + ", ".join(f"{n['sep']:.1f}\" G={n['phot_g_mean_mag']:.1f}" for n in bright))
    zt = L[L.source_id == c.source_id].groupby("band").med.median()
    zmin = min([zt.get(b, 99) for b in "gr"])
    if zmin < G - 0.5:
        fails.append(f"ZTF median {zmin:.2f} > 0.5 mag brighter than G {G:.2f} (blend)")
    plx, poe, bprp, ruwe = o.get("parallax"), o.get("parallax_over_error"), o.get("bp_rp"), o.get("ruwe")
    MG = G + 5 * math.log10(plx / 100) if plx and plx > 0 else None
    wd = "unknown"
    if MG is not None and bprp is not None:
        wdline, msline = 9.0 + 2.5 * bprp, 6 + 5 * bprp
        lo = G + 5 * math.log10(max(plx - o["parallax"] / poe, 1e-3) / 100)       # 1-sigma faint-parallax side
        wd = "WD sequence" if MG >= wdline else ("gap" if MG >= msline else "main sequence")
        if wd != "WD sequence" and lo >= wdline:
            wd = "WD sequence (within 1 sigma)"
        if wd in ("gap", "main sequence"):
            fails.append(f"CMD: M_G={MG:.2f} at BP-RP={bprp:.2f} is in the {wd}")
    pwd = float(o.get("gf21", {}).get("Pwd", "nan") or "nan")
    if not pwd >= 0.75:
        fails.append(f"Pwd={pwd}")
    if poe is not None and poe < 3:
        notes.append(f"parallax_over_error={poe:.1f} (weak)")
    if ruwe is not None and ruwe > 1.4:
        notes.append(f"RUWE={ruwe:.2f}")
    sim = o.get("simbad") or []
    vsx = o.get("vsx") or []
    rows.append(dict(source_id=c.source_id, ra=c.ra, dec=c.dec, G=round(G, 3), bp_rp=bprp and round(bprp, 3),
                     parallax=plx and round(plx, 3), poe=poe and round(poe, 1), ruwe=ruwe and round(ruwe, 2),
                     M_G=MG and round(MG, 2), cmd=wd, Pwd=pwd, period_min=round(c.period_min, 4), period_best_min=round(P_true, 4),
                     log_fap=round(c.log_fap, 1), other_log_fap=round(c.other_log_fap, 1), power=round(c.power, 3),
                     amp_mag_5_95=round(L[L.source_id == c.source_id].amp.max(), 2),
                     n_lc=int((L.source_id == c.source_id).sum()), n_det=len(k), n_clean=len(clean),
                     clean_lcs=" ".join(f"{r.band}{r.field}/{r.rcid}" for r in clean.itertuples()),
                     simbad="; ".join(f"{s['main_id']} [{s['otype']}{(' '+str(s['sp_type'])) if str(s['sp_type']) not in ('nan','') else ''}] {s['sep']}\"" for s in sim),
                     vsx="; ".join(f"{v.get('Name')} {v.get('VariabilityType')} P={v.get('Period','')}" for v in vsx) if isinstance(vsx, list) else str(vsx),
                     vanroestel=(o["vanroestel"]["ztfname"] + " P=" + o["vanroestel"]["period"]) if o.get("vanroestel") else "",
                     vizier=" ".join(o.get("vizier", [])) if isinstance(o.get("vizier"), list) else str(o.get("vizier")),
                     alerce="; ".join(f"{a['oid']}:" + ",".join(f"{t[1]}({t[2]})" for t in a.get("top", [])[:2]) for a in o["alerce"]) if isinstance(o.get("alerce"), list) else str(o.get("alerce")),
                     dr4_flag=";".join(d["phot_variable_flag"] for d in (o.get("dr4") or [])),
                     verdict="FAIL" if fails else "PASS", fails=" | ".join(fails), notes=" | ".join(notes)))
D = pd.DataFrame(rows); D.to_csv("candidates_vetted.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
print(D[["source_id", "G", "M_G", "bp_rp", "cmd", "Pwd", "period_best_min", "n_clean", "verdict", "fails", "notes"]].to_string())
