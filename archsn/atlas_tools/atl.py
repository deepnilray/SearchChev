"""Download finished ATLAS forced-photometry jobs (ours, by job id) and score them against the Gaia flare time.
CONFIRMED-REAL: >=2 nights with nightly flux >=5 sigma in [tpeak-60, tpeak+100] d and baseline (t<tpeak-150 or t>tpeak+400)
5-sigma-night fraction < 0.05. DETECTED (also varies outside): flare-window detections but baseline fraction >= 0.05.
NOT SEEN: window covered (>=3 nights) but <2 detections. NO ATLAS COVERAGE: <3 nights in window."""
import os, io, json, glob, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
P='/home/claude/work/priv/'
jobs=[]; [jobs.extend(json.load(open(f))) for f in glob.glob('jobs_*.json')]
os.makedirs('res',exist_ok=True)
def fetch(j):
    f=f"res/job{j['id']}.txt"
    if os.path.exists(f): return 'have'
    try:
        q=requests.get(f"https://fallingstar-data.com/forcedphot/queue/{j['id']}/",timeout=20).json()
        if not q.get('finishtimestamp') or not q.get('result_url'): return 'pending'
        t=requests.get(q['result_url'],timeout=60).text
        open(f,'w').write(t); return 'got'
    except Exception: return 'err'
with ThreadPoolExecutor(10) as ex: st=list(ex.map(fetch,jobs))
print({k:st.count(k) for k in set(st)})
# targets: positions -> source_id, tpeak
ci=pd.read_parquet(P+'archsn__private__ccd_in.parquet')[['source_id','ra','dec','t_peak_mjd']]
po=pd.read_parquet(P+'archsn__private__pool.parquet'); tcol='t_peak' if 't_peak' in po else None
po=po[['source_id','ra','dec',tcol]].rename(columns={tcol:'t_peak_mjd'}); po['t_peak_mjd']=po.t_peak_mjd+55197*(po.t_peak_mjd.median()<20000)
T=pd.concat([ci,po]).drop_duplicates('source_id'); T['source_id']=T.source_id.astype(str)
from astropy.coordinates import SkyCoord; import astropy.units as u
C=SkyCoord(T.ra.values*u.deg,T.dec.values*u.deg)
rows=[]
for j in jobs:
    f=f"res/job{j['id']}.txt"
    if not os.path.exists(f): continue
    c=SkyCoord(float(j['ra'])*u.deg,float(j['dec'])*u.deg); i,d,_=c.match_to_catalog_sky(C)
    if d.arcsec>1: rows.append(dict(job=j['id'],source_id=None,atlas='UNMATCHED')); continue
    t=T.iloc[int(i)]; tp=float(t.t_peak_mjd)
    try: a=pd.read_csv(f,sep=r'\s+'); a.columns=[c.lstrip('#') for c in a.columns]
    except Exception: rows.append(dict(job=j['id'],source_id=t.source_id,atlas='EMPTY')); continue
    if len(a)==0 or 'uJy' not in a: rows.append(dict(job=j['id'],source_id=t.source_id,atlas='NO ATLAS COVERAGE',tpeak=tp)); continue
    a=a[(a.duJy>0)&(a.duJy<1e4)]
    a['n']=np.floor(a.MJD); w=1/a.duJy**2
    g=a.assign(w=w,wf=w*a.uJy).groupby('n').agg(W=('w','sum'),WF=('wf','sum'))
    g['f']=g.WF/g.W; g['e']=1/np.sqrt(g.W); g['s']=g.f/g.e; m=g.index.values
    win=(m>=tp-60)&(m<=tp+100); base=(m<tp-150)|(m>tp+400)
    nd=int((g.s[win]>=5).sum()); nwin=int(win.sum()); bf=float((g.s[base]>=5).mean()) if base.sum() else np.nan
    if nwin<3: v='NO ATLAS COVERAGE'
    elif nd>=2 and (np.isnan(bf) or bf<0.05): v='CONFIRMED-REAL'
    elif nd>=2: v='DETECTED (also varies outside)'
    else: v='NOT SEEN'
    rows.append(dict(job=j['id'],source_id=t.source_id,ra=t.ra,dec=t.dec,tpeak=tp,atlas=v,n_det5=nd,n_win=nwin,max_snr=float(g.s[win].max()) if nwin else np.nan,base_frac=bf,n_base=int(base.sum())))
S=pd.DataFrame(rows); S.to_csv('scores.csv',index=False); print(S.atlas.value_counts().to_dict())
