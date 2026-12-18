"""Typed Gaia-alerted supernovae for the control set (gate G-ctrl), shared by xpfetch.py and fit_targets.py so both pick
the same controls.  Source 1: the Gaia Science Alerts index (gsaweb); its Comment field holds unquoted commas, so lines
are re-joined, never skipped.  Source 2, when gsaweb cannot be reached (it times out from GitHub runners): the TNS export
archsn/tns_gaia_typed.csv committed with the code (typed SNe with GaiaAlerts among their groups, 2014-07..2019-12),
keeping objects whose discovery internal name is a Gaia alert name (GaiaNNxxx), so the match to alerts_cache.csv is by
name; type from the TNS classification, peak guess = TNS discovery date, z = TNS redshift.  Source 3: the same query
live on TNS.
typed_alerts() -> DataFrame(name, type in {Ia, II}, mag, mjd, zc, src)."""
import io, os, csv, re, time
import numpy as np, pandas as pd, requests

MAG_WINDOW = (16.5, 19.5)         # the targets' brightness range; both scripts keep only controls inside it

def _gsaweb(S):
    r = S.get("https://gsaweb.ast.cam.ac.uk/alerts/alertsindex.csv", timeout=30); r.raise_for_status()
    rd = list(csv.reader(io.StringIO(r.text), skipinitialspace=True))
    hdr = [c.strip("# ").strip() for c in rd[0]]; ic = [h.lower() for h in hdr].index("comment")
    rows = []
    for p in rd[1:]:
        if len(p) < len(hdr): continue
        x = len(p) - len(hdr)                       # unquoted commas inside Comment
        p = p[:ic] + [",".join(p[ic:ic + x + 1])] + p[ic + x + 1:]
        rows.append(dict(zip(hdr, [v.strip() for v in p])))
    g = pd.DataFrame(rows); col = {c.lower(): c for c in g.columns}
    # Class is authoritative; Comment only when Class does not name an SN, and not when the comment negates
    c1, c2 = g[col["class"]].fillna(""), g[col["comment"]].fillna("")
    txt = c1.where(c1.str.contains("SN", case=False), c1 + " " + c2.where(~c2.str.contains(r"\b(?:not|no|non)\b", case=False), ""))
    typ = np.where(txt.str.contains(r"\bSN ?Ia\b", case=False), "Ia", np.where(txt.str.contains(r"\bSN ?II", case=False), "II", None))
    from astropy.time import Time
    d = pd.to_datetime(g[col["date"]], errors="coerce")
    return pd.DataFrame(dict(name=g[col["name"]].astype(str).str.strip(), type=typ,
                             mag=pd.to_numeric(g[col["alertmag"]], errors="coerce"),
                             mjd=[Time(x.strftime("%Y-%m-%dT%H:%M:%S")).mjd if pd.notna(x) else np.nan for x in d],
                             zc=(c1 + " " + c2).str.extract(r"z\s*[=~]\s*(0\.\d+)", expand=False).astype(float), src="gsaweb"))

def _from_tns_table(d, src):
    """TNS objects whose discovery internal name is a Gaia alert name -> typed alerts (alert name = that name, so
    matching to alerts_cache.csv source_ids is exact; Discovery Mag is then the Gaia alert G)."""
    from astropy.time import Time
    d = d[d["Disc. Internal Name"].astype(str).str.strip().str.match(r"^Gaia\d\d[a-z]+$")]
    t = d["Obj. Type"].astype(str)
    typ = np.where(t.str.match(r"^SN Ia"), "Ia", np.where(t.str.match(r"^SN II"), "II", None))
    dd = pd.to_datetime(d["Discovery Date (UT)"], errors="coerce")
    return pd.DataFrame(dict(name=d["Disc. Internal Name"].astype(str).str.strip(), type=typ,
                             mag=pd.to_numeric(d["Discovery Mag/Flux"], errors="coerce"),
                             mjd=[Time(x.strftime("%Y-%m-%dT%H:%M:%S")).mjd if pd.notna(x) else np.nan for x in dd],
                             zc=pd.to_numeric(d["Redshift"], errors="coerce"), src=src))

SAVED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tns_gaia_typed.csv")

def _tns(S):
    out = []
    for page in range(40):
        params = {"internal_name": "Gaia", "classified_sne": 1, "format": "csv", "num_page": 500, "page": page,
                  "date_start[date]": "2014-07-01", "date_end[date]": "2020-02-01"}
        for k in range(4):
            try:
                r = S.get("https://www.wis-tns.org/search", params=params, timeout=180,
                          headers={"User-Agent": "Mozilla/5.0 (SearchChev research)"})
                if r.status_code == 200 and r.text.startswith('"ID"'): break
            except requests.RequestException: pass
            time.sleep(20 * (k + 1))
        else: break
        d = pd.read_csv(io.StringIO(r.text))
        if not len(d): break
        out.append(d); time.sleep(3)
        if len(d) < 500: break
    if not out: raise RuntimeError("TNS fallback returned nothing")
    return _from_tns_table(pd.concat(out, ignore_index=True), "tns_live")

def typed_alerts(S=None, log=print):
    S = S or requests.Session()
    try: g = _gsaweb(S)
    except Exception as e:
        log("gsaweb alerts index unavailable:", repr(e)[:150])
        g = None
    if g is None and os.path.exists(SAVED):        # TNS export committed with the code: no network needed
        g = _from_tns_table(pd.read_csv(SAVED), "tns_saved")
        if len(g) < 100: log("saved TNS export gives only", len(g)); g = None
    if g is None: g = _tns(S)
    g = g[g.type.notna() & g.mag.between(*MAG_WINDOW)].drop_duplicates("name")
    log(f"typed alerts in {MAG_WINDOW}: {len(g)} ({(g.type == 'Ia').sum()} Ia, {(g.type == 'II').sum()} II) from {g.src.iloc[0] if len(g) else '-'}")
    return g

BINS = ((16.5, 17.5), (17.5, 18.5), (18.5, 19.5))   # the alert-magnitude bins gate G-ctrl is scored in

def pick_controls(g, have=(), per_bin=9):
    """Controls spread over the magnitude bins (per_bin of each type in each bin), so G-ctrl can be scored in the
    bins where the targets lie (peak G 18-20); sources whose spectra are already saved (have) come first, then by
    alert magnitude.  g needs columns name, type, mag, source_id."""
    g = g.assign(_have=~g.source_id.isin(set(have)))
    out = []
    for t in ("Ia", "II"):
        for lo, hi in BINS:
            out.append(g[(g.type == t) & (g.mag >= lo) & (g.mag < hi)].sort_values(["_have", "mag"]).head(per_bin))
    return pd.concat(out).drop(columns="_have").drop_duplicates("source_id")
