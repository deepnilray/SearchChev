"""ZVAR prior-art check on GitHub Actions. Credentials come only from the repository secrets ZVAR_USERNAME and
ZVAR_PASSWORD (set by Deepnil in Settings -> Secrets and variables -> Actions); they are never written anywhere.
Input: any zvar/in_*.csv with columns source_id, ra, dec, period_d (our period, days).
Output: zvar/out_<name>.csv: every ZVAR period within 2 arcsec, and a match flag (period within 1% of ours at x0.5, x1, x2,
any significance; the significance and FAP are kept so the rule can be tightened later)."""
import glob, json, os, sys, time, pandas as pd, requests
API = "https://api.zvar.caltech.edu"
u, p = os.environ.get("ZVAR_USERNAME"), os.environ.get("ZVAR_PASSWORD")
if not u or not p: sys.exit("ZVAR_USERNAME / ZVAR_PASSWORD secrets are not set; nothing done")
tok = requests.post(API + "/auth", data=dict(username=u, password=p), timeout=60).json()["access_token"]
H = {"Authorization": "Bearer " + tok}
for f in sorted(glob.glob(os.path.join(os.path.dirname(__file__), "in_*.csv"))):
    T = pd.read_csv(f); rows = []
    for i in range(0, len(T), 200):
        chunk = T.iloc[i:i + 200]
        body = dict(positions=[dict(name=str(r.source_id), ra=float(r.ra), dec=float(r.dec)) for r in chunk.itertuples()],
                    radius=float(chunk.radius_arcsec.iloc[0]) if "radius_arcsec" in chunk else 2.0,
                    exclude_duplicate_freqs=False)
        for k in range(6):
            r = requests.post(API + "/imdiff/cone_search", json=body, headers=H, timeout=600)
            if r.ok: res = r.json(); break
            print("retry", r.status_code, r.text[:200], flush=True); time.sleep(30 * (k + 1))
        else:
            sys.exit("ZVAR cone search failed")
        for name, srcs in res.items():
            ours = float(T.loc[T.source_id.astype(str) == name, "period_d"].iloc[0])
            if not srcs: rows.append(dict(source_id=name, our_period_d=ours, psid=None)); continue
            for s in srcs:
                ps = (s.get("periods") or []) + (s.get("periods_combined") or []) + (s.get("periods_long") or [])
                if not ps: rows.append(dict(source_id=name, our_period_d=ours, psid=s["psid"])); continue
                for q in ps:
                    m = any(abs(q["period"] / (ours * k) - 1) < 0.01 for k in (0.5, 1, 2))
                    rows.append(dict(source_id=name, our_period_d=ours, psid=s["psid"], gaia_id=s.get("gaia_id"),
                                     zvar_period_d=q["period"], significance=q["significance"], band=q.get("band"),
                                     field=q["field"], match=m))
    O = pd.DataFrame(rows); out = f.replace("in_", "out_"); O.to_csv(out, index=False)
    hit = O.groupby("source_id")["match"].apply(lambda x: bool(x.fillna(False).any())) if "match" in O else pd.Series(dtype=bool)
    print(os.path.basename(f), "objects", T.source_id.nunique(), "ZVAR period match", int(hit.sum()))
