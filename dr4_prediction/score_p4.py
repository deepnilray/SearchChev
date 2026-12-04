"""P4 (amendment 29 Nov): in the 280 selection-function partitions, the fraction of ZTF-detected periodic variables with a
DR4 variability result exceeds the DR3 value in every S/N bin of Table 1 and rises most in the lowest S/N bin.
Same detections, filters and SCoPe gate as paper/v2/b_analysis.py (SFRERUN rows, det_clf). DR4 flags: sf_dr4_xmatch.csv.
Run from the repository root with SFRERUN=/home/claude/sf/sfr2."""
import os,glob,json,numpy as np,pandas as pd
SF='/home/claude/sf'
R=pd.concat([pd.read_csv(f) for f in glob.glob(os.environ['SFRERUN']+'/shard*/sf_rows.csv')],ignore_index=True)
R=R[R.det_clf.astype(bool)].drop_duplicates(['group','source_id'])
for c in ('amp','period','amp_over_err','G'): R[c]=R[c].astype(float)
R['tile']=R.tile.astype(str)
R=R[~((R.group=='flagged')&R.gaia_class.fillna('').isin(['AGN','GALAXY']))]
SC=pd.read_parquet('paper/v2/scope_sf.parquet'); R['sc']=R.source_id.isin(set(SC[SC.scope_var].gaia_id))
X=pd.read_csv('dr4_prediction/sf_dr4_xmatch.csv'); fl=dict(zip(X.dr3_source_id,X.phot_variable_flag))
R['f4']=R.source_id.map(fl); R['v3']=R.group.eq('flagged'); R['v4']=R.f4.eq('VARIABLE'); R['vp4']=R.f4.isin(['VARIABLE','POSSIBLE'])
tiles=sorted(set(str(t) for t in json.load(open('freeze/denominator_tiles.json'))))
rng=np.random.default_rng(20261128); BOOT=[rng.integers(0,len(tiles),len(tiles)) for _ in range(2000)]
def frac(d,col):
    k=d.groupby('tile')[col].sum().reindex(tiles,fill_value=0).values; n=d.groupby('tile').size().reindex(tiles,fill_value=0).values
    bs=[k[i].sum()/max(n[i].sum(),1) for i in BOOT]; return k.sum()/max(n.sum(),1),*np.percentile(bs,[2.5,97.5])
def dpair(d):  # bootstrap of the DR4-DR3 difference
    a=d.groupby('tile').v4.sum().reindex(tiles,fill_value=0).values; b=d.groupby('tile').v3.sum().reindex(tiles,fill_value=0).values
    n=d.groupby('tile').size().reindex(tiles,fill_value=0).values
    bs=[(a[i].sum()-b[i].sum())/max(n[i].sum(),1) for i in BOOT]; return (a.sum()-b.sum())/n.sum(),*np.percentile(bs,[2.5,97.5])
rows=[]
for way,d0 in (('sc',R[R.sc]),('all',R)):
    for lo,hi in ((5,8),(8,12),(12,20),(20,1e9),(5,1e9)):
        d=d0[(d0.amp_over_err>=lo)&(d0.amp_over_err<hi)]
        rows.append(dict(way=way,lo=lo,hi=hi,n=len(d),unmatched=int(d.f4.isna().sum()),
            C3=frac(d,'v3'),C4=frac(d,'v4'),C4p=frac(d,'vp4'),dC=dpair(d)))
T=pd.DataFrame(rows); T.to_csv('dr4_prediction/p4_bins.csv',index=False); pd.set_option('display.width',250); print(T)
sc=T[(T.way=='sc')&(T.hi<1e9)|(T.way=='sc')&(T.lo==20)]
sc=T[(T.way=='sc')&~((T.lo==5)&(T.hi==1e9))]
up=all(r.C4[0]>r.C3[0] for r in sc.itertuples()); most=sc.dC.apply(lambda x:x[0]).idxmax()==sc.index[0]
print('P4 every bin up:',up,' largest rise in lowest S/N bin:',most, '=> PASS' if up and most else '=> FAIL')
