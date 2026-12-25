import sys,json,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/home/claude/tnslog/archsn'); import lcfit
from astropy.cosmology import Planck18
plt.rcParams.update({'pdf.fonttype':42,'font.size':8,'axes.linewidth':0.6})
W='/home/claude/work/'
L=pd.read_csv('/home/claude/tnslog/archsn/TNS_filed_channel21.csv',dtype=str).set_index('name').source_id
p=pd.read_parquet(W+'priv/archsn__private__pool.parquet');p['source_id']=p.source_id.astype(str);p=p.drop_duplicates('source_id').set_index('source_id')
ft=pd.read_csv(W+'priv/results__fit__fit_targets.csv',dtype={'source_id':str}) if False else None
sc=pd.read_csv(W+'atlas/scores.csv',dtype={'source_id':str})
ZP={'g':25.6874,'bp':25.3385,'rp':24.7479}
def gaia(s):
    f=p.file.get(s) or lcfit.file_for(int(s))
    lc=lcfit.light_curve(int(s),f); lc=lc[lc.flux>0].copy(); lc['mag']=[ZP[b]-2.5*np.log10(x) for b,x in zip(lc.band,lc.flux)]; return lc
ex=[('AT 2018mxg','A'),('AT 2016jns','A'),('AT 2018mxm','G'),('AT 2015jw','G')]
fig,ax=plt.subplots(2,2,figsize=(7.0,4.6))
out={}
for a,(n,r) in zip(ax.ravel(),ex):
    s=L[n]; lc=gaia(s); tp=p.t_peak[s]; tp=tp+55197 if tp<20000 else tp
    for b,c,lab in [('g','k','G'),('bp','tab:blue','BP'),('rp','tab:red','RP')]:
        q=lc[lc.band==b]; a.plot(q.mjd-tp,q.mag,'o',ms=2.2,c=c,label=lab,mew=0)
    a.invert_yaxis(); a.set_xlim(-250,450); a.set_title(f"{n} ({'ATLAS-confirmed' if r=='A' else 'Gaia-only route'})",fontsize=8)
    a.set_xlabel('Days from Gaia peak'); a.set_ylabel('Gaia magnitude')
    if r=='A':
        j=sc[(sc.source_id==s)&sc.atlas.str.startswith('CONFIRMED',na=False)].sort_values('max_snr').job.iloc[-1]
        t=pd.read_csv(W+f'atlas/res/job{j}.txt',sep=r'\s+'); t.columns=[c.lstrip('#') for c in t.columns]
        t=t[(t.duJy>0)&(t.duJy<1e4)]; t['n']=np.floor(t.MJD); t['w']=1/t.duJy**2
        g=t.assign(wf=t.w*t.uJy).groupby(['n','F']).agg(W=('w','sum'),WF=('wf','sum'),m=('MJD','mean')).reset_index()
        g['f']=g.WF/g.W; g['e']=1/np.sqrt(g.W); g=g[(g.m-tp>-250)&(g.m-tp<450)]; g=g[g.e<2.5*g.e.median()]
        a2=a.twinx()
        for F,c in [('o','darkorange'),('c','teal')]:
            h=g[g.F==F]; a2.errorbar(h.m-tp,h.f,h.e,fmt='s',ms=1.8,c=c,alpha=.55,lw=.4,label=f'ATLAS {F}')
        a2.set_ylabel(r'ATLAS flux ($\mu$Jy)',fontsize=7); a2.tick_params(labelsize=7); top=np.percentile(g.f+g.e,99.5); a2.set_ylim(-0.25*top,1.6*top)
        h1,l1=a.get_legend_handles_labels(); h2,l2=a2.get_legend_handles_labels(); a2.legend(h1+h2,l1+l2,fontsize=6,loc='upper right',frameon=False,ncol=1)
    if r!='A': a.legend(fontsize=6,loc='upper right',frameon=False)
plt.tight_layout(); plt.savefig('fig_examples.pdf'); plt.savefig('/tmp/fig_examples.png',dpi=110)
