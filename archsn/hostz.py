"""Host redshifts for the channel 21 TNS transients (positions public on TNS; the Gaia source is the host galaxy).
Sources, nearest match within 2":
  ls   : Legacy Surveys DR10 photometric redshift (NOIRLab Data Lab, ls_dr10.tractor + ls_dr10.photo_z; z_phot_mean,
         68% interval, and z_spec where Legacy has one)
  sdss : SDSS DR18 Photoz (zPhot, zErr) and SpecObj (z, zWarning) via SkyServer SQL
Failures are recorded as UNAVAILABLE, never as 'no redshift'.
usage: python hostz.py archsn/specz_targets.csv OUT.csv"""
import sys, io, time, urllib.parse, numpy as np, pandas as pd, requests

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def get(url, params, tries=3, headers=None):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=120, headers=headers or {})
            if r.status_code == 200 and r.text.strip() and not r.text.lstrip().startswith(("<", "{\"error", "ERROR")):
                return r.text
            log("  http", r.status_code, url.split("/")[2])
        except Exception as e:
            log("  error", type(e).__name__, url.split("/")[2])
        time.sleep(15 * (k + 1))
    return None

def ls(ra, dec):
    sql = (f"SELECT t.ls_id, t.type, q3c_dist(t.ra, t.dec, {ra}, {dec})*3600 AS sep, p.z_phot_mean, p.z_phot_l68, "
           f"p.z_phot_u68, p.z_phot_l95, p.z_phot_u95, p.z_spec FROM ls_dr10.tractor AS t JOIN ls_dr10.photo_z AS p "
           f"ON t.ls_id = p.ls_id WHERE q3c_radial_query(t.ra, t.dec, {ra}, {dec}, {2/3600}) ORDER BY sep LIMIT 1")
    t = get("https://datalab.noirlab.edu/query/query", dict(sql=sql, ofmt="csv"), headers={"X-DL-AuthToken": "anonymous.0.0.anon_access"})
    if t is None: return dict(ls_status="UNAVAILABLE")
    d = pd.read_csv(io.StringIO(t))
    if d.empty: return dict(ls_status="NONE")
    r = d.iloc[0]; return dict(ls_status="OK", ls_type=r["type"], ls_sep=r["sep"], ls_zphot=r["z_phot_mean"],
                               ls_l68=r["z_phot_l68"], ls_u68=r["z_phot_u68"], ls_l95=r["z_phot_l95"],
                               ls_u95=r["z_phot_u95"], ls_zspec=r["z_spec"])

def sdss(ra, dec):
    sql = (f"SELECT TOP 1 n.distance*60 AS sep, pz.z AS zphot, pz.zErr AS zphot_err, s.z AS zspec, s.zWarning "
           f"FROM dbo.fGetNearestObjEq({ra}, {dec}, {2/60}) AS n LEFT JOIN Photoz AS pz ON pz.objID = n.objID "
           f"LEFT JOIN SpecObj AS s ON s.bestObjID = n.objID ORDER BY n.distance")
    t = get("https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch", dict(cmd=sql, format="csv"))
    if t is None: return dict(sdss_status="UNAVAILABLE")
    lines = [l for l in t.splitlines() if l and not l.startswith("#")]
    d = pd.read_csv(io.StringIO("\n".join(lines)))
    if d.empty: return dict(sdss_status="NONE")
    r = d.iloc[0]; return dict(sdss_status="OK", sdss_sep=r["sep"], sdss_zphot=r["zphot"], sdss_zphot_err=r["zphot_err"],
                               sdss_zspec=r["zspec"], sdss_zwarn=r["zWarning"])

def main():
    T = pd.read_csv(sys.argv[1], dtype={"source_id": str}); rows = []
    for t in T.itertuples():
        row = dict(tns_name=t.tns_name, source_id=t.source_id); row.update(ls(t.ra, t.dec)); row.update(sdss(t.ra, t.dec))
        rows.append(row); log(t.tns_name, row.get("ls_status"), row.get("ls_zphot"), row.get("sdss_status"), row.get("sdss_zspec"))
    pd.DataFrame(rows).to_csv(sys.argv[2], index=False)

if __name__ == "__main__":
    main()
