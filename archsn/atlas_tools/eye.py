import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/home/claude/searchchev/archsn'); import lcfit
from concurrent.futures import ThreadPoolExecutor
inp,out=sys.argv[1],sys.argv[2]
N=pd.read_csv(inp,dtype={'source_id':str}); S=pd.read_csv('scores.csv',dtype={'source_id':str})
po=pd.read_parquet('/home/claude/work/priv/archsn__private__pool.parquet'); po['source_id']=po.source_id.astype(str)
fc=[c for c in po.columns if c in ('file','lc_file','path')][0]; FILE=po.set_index('source_id')[fc]
def lc(s): return lcfit.light_curve(s,FILE[s])
with ThreadPoolExecutor(8) as ex: LC=dict(zip(N.source_id,ex.map(lc,N.source_id)))
k=len(N); fig,ax=plt.subplots(2,k,figsize=(4.5*k,7),squeeze=False)
for i,r in enumerate(N.itertuples()):
    g=LC[r.source_id]; a=ax[0,i]
    for b,s,zp in [('g','k.',25.6874),('bp','b.',25.3385),('rp','r.',24.7479)]:
        q=g[(g.band==b)&(g.flux>0)]; a.plot(q.mjd,zp-2.5*np.log10(q.flux),s,ms=4)
    a.invert_yaxis(); a.axvline(r.tpeak,c='orange'); a.set_title(f'{i} ..{r.source_id[-5:]} Gaia',fontsize=9)
    j=S[S.source_id==r.source_id].job.iloc[0]; A=pd.read_csv(f'res/job{j}.txt',sep=r'\s+'); A.columns=[c.lstrip('#') for c in A.columns]; A=A[(A.duJy>0)&(A.duJy<1e4)]
    A['n']=np.floor(A.MJD); w=1/A.duJy**2; G=A.assign(w=w,wf=w*A.uJy).groupby('n').agg(W=('w','sum'),WF=('wf','sum'))
    b=ax[1,i]; b.plot(G.index,G.WF/G.W,'.',c='purple',ms=3); b.axvline(r.tpeak,c='k'); b.set_xlim(r.tpeak-500,r.tpeak+700)
    lo,hi=np.nanpercentile(G.WF/G.W,[1,99.5]); b.set_ylim(lo-20,hi+20); b.set_title(f'ATLAS n{r.n_det5} pk{r.max_snr:.0f}',fontsize=9)
plt.tight_layout(); plt.savefig(out,dpi=50)
