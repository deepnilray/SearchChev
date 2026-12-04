"""Same matching as build_dr4_xmatch.py (dr3_neighbourhood, probable_match first then smallest distance; 1-arcsec
fallback), using direct ID lists instead of table uploads. In: sf_ids.csv. Out: sf_dr4_xmatch.csv."""
import pandas as pd,requests,io,time,sys
U='https://gaia.ari.uni-heidelberg.de/tap/sync'
def run(q):
    for k in range(5):
        try:
            r=requests.post(U,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=300)
            if r.ok: return pd.read_csv(io.StringIO(r.text))
            print(r.status_code,r.text[:200],flush=True)
        except Exception as e: print(e,flush=True)
        time.sleep(10*(k+1))
    raise SystemExit('failed')
ids=pd.read_csv('sf_ids.csv').id.astype('int64').unique()
out=[]
for i in range(0,len(ids),500):
    L=','.join(map(str,ids[i:i+500]))
    out.append(run(f"SELECT n.dr3_source_id, n.source_id AS dr4_source_id, n.angular_distance, n.probable_match, g.phot_variable_flag FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.dr3_source_id IN ({L})"))
    print(i,flush=True)
N=pd.concat(out);N['pm']=N.probable_match.astype(str).str.lower().isin(['true','1','t'])
N=N.sort_values(['dr3_source_id','pm','angular_distance'],ascending=[True,False,True]).drop_duplicates('dr3_source_id');N['match']='neighbourhood'
miss=[x for x in ids if x not in set(N.dr3_source_id)];print('missing',len(miss),flush=True)
F=[]
for i in range(0,len(miss),200):
    L=','.join(map(str,miss[i:i+200]))
    p=run(f"SELECT source_id,ra,dec FROM gaiadr3.gaia_source WHERE source_id IN ({L})")
    for r in p.itertuples():
        x=run(f"SELECT source_id AS dr4_source_id, phot_variable_flag, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3.6e6 AS angular_distance FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},0.000278))")
        if len(x): x=x.sort_values('angular_distance').iloc[:1].copy(); x['dr3_source_id']=r.source_id; F.append(x)
F=pd.concat(F) if F else pd.DataFrame(columns=['dr3_source_id']);F['match']='position_1arcsec'
X=pd.concat([N,F])[['dr3_source_id','dr4_source_id','match','phot_variable_flag','angular_distance']]
X.to_csv('sf_dr4_xmatch.csv',index=False);print('wrote',len(X),'of',len(ids))
