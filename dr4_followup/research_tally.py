"""Combine the DR4 re-search PASS stars with the prior-art, ZVAR and DR4 light-curve checks and a Gaia DR4 close-neighbour test.
usage: python dr4_followup/research_tally.py DEC_PRIORART DEC_ZVAR PASS_NOW.csv OUT.csv   (inputs decrypted outside the repo)"""
import io, json, os, sys, pandas as pd, requests
sys.path.insert(0, "priorart")
import verdict as V
pa, zd, now, out = sys.argv[1:]
T = pd.read_csv(now)
checked = pd.read_csv("priorart/in_dr4search.csv")
def q(s):
    r = requests.post("https://gaia.ari.uni-heidelberg.de/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s), timeout=300)
    r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
res = {}
for l in open(f"{pa}/out_dr4search_evidence.jsonl"):
    e = json.loads(l); res.setdefault(e["source_id"], {})[e["source"]] = e
Z = pd.read_csv(f"{zd}/out_dr4search.csv", dtype={"source_id": "int64"})
L = pd.read_csv(f"{pa}/dr4lc_dr4search.csv", dtype={"source_id": "int64"}).set_index("source_id")
rows = []
for r in T.itertuples():
    c = q(f"select source_id,phot_variable_flag,distance(point('ICRS',ra,dec),point('ICRS',{r.ra},{r.dec}))*3600 as sep from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{r.ra},{r.dec},{3/3600}))")
    assert (c.source_id == r.source_id).any()
    self_flag = c[c.source_id == r.source_id].phot_variable_flag.iloc[0]
    n = c[(c.source_id != r.source_id) & (c.phot_variable_flag == "VARIABLE") & (c.sep < 2)]
    d = dict(source_id=r.source_id, ra=r.ra, dec=r.dec, period_d=r.period_d, dr4_flag=self_flag,
             dr4_variable_neighbour_2as=len(n) > 0, neighbour_sep_as=n.sep.min() if len(n) else None,
             checked=r.source_id in res)
    if d["checked"]:
        s = dict(res[r.source_id]); g = Z[Z.source_id == r.source_id]
        hits = [dict(name=f"ZVAR psid {int(p)}", periods=list(h.zvar_period_d.dropna()), sep=None) for p, h in g.dropna(subset=["psid"]).groupby("psid")] if "zvar_period_d" in g else []
        assert len(g), "no ZVAR answer"
        s["zvar"] = dict(status="OK", error="", hits=hits)
        d["prior_art"] = V.verdict(r.period_d, s)["verdict"]
        if r.source_id in L.index:
            x = L.loc[r.source_id]; d["dr4_epochs"] = x.n_epochs; d["dr4_lc_shows_period"] = x.get("gaia_dr4_shows_period")
    rows.append(d)
o = pd.DataFrame(rows); o.to_csv(out, index=False)
def tally(name, g):
    print(f"[{name}] n={len(g)} self flag {g.dr4_flag.value_counts().to_dict()}")
    if "prior_art" in g:
        print("  prior art", g.prior_art.value_counts().to_dict(), "| DR4 lc shows period", g.dr4_lc_shows_period.astype(str).value_counts().to_dict(), "| epochs>=15", int((g.dr4_epochs >= 15).sum()))
tally("all PASS", o); tally("DR4 VARIABLE neighbour <2as", o[o.dr4_variable_neighbour_2as]); tally("no such neighbour", o[~o.dr4_variable_neighbour_2as])
print("not yet run through the checks:", int((~o.checked).sum()), "of which with VARIABLE neighbour", int((~o.checked & o.dr4_variable_neighbour_2as).sum()))
print("NEW (checked, no VARIABLE neighbour):", int(((o.prior_art == "NEW") & ~o.dr4_variable_neighbour_2as).sum()))
