"""P3 scoring (4 Dec 2026): Cochran-Armitage trend of DR4 VARIABLE fraction vs bins among the 5,778 v1 candidates."""
import numpy as np, pandas as pd
from scipy import stats
C=pd.read_csv('prediction_candidates.csv'); F=pd.read_csv('dr4_flags_raw.csv')
F=F.sort_values(['sid','probable_match','angular_distance'],ascending=[True,False,True]).drop_duplicates('sid')
m=C.merge(F,left_on='source_id',right_on='sid',how='left')
m=m[m.phot_variable_flag.isin(['VARIABLE','POSSIBLE','NON_VARIABLE'])].copy()
m['var']=(m.phot_variable_flag=='VARIABLE').astype(int)
print('candidates',len(C),'matched with a DR4 flag',len(m),'VARIABLE',m['var'].sum())
def wil(k,n,z=1.96):
    p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return c-h,c+h
def ca(k,n,s):
    k,n,s=map(np.asarray,(k,n,s));N=n.sum();p=k.sum()/N
    T=(s*(k-n*p)).sum();v=p*(1-p)*(n*s*s).sum()-p*(1-p)*(n*s).sum()**2/N
    z=T/np.sqrt(v);return z
def run(name,col,edges,sign,sub=None):
    d=m.copy(); d['bin']=pd.cut(d[col],edges,right=False,include_lowest=True)
    t=d.groupby('bin',observed=True)['var'].agg(['sum','count']).reset_index()
    t[['lo95','hi95']]=[wil(a,b) for a,b in zip(t['sum'],t['count'])]; t['frac']=t['sum']/t['count']; t.insert(0,'variable',name)
    t['bin']=t['bin'].astype(str); lo=[float(x.split(',')[0].strip('[(')) for x in t['bin']]
    use=t if sub is None else t[[l>=sub for l in lo]]
    z=ca(use['sum'],use['count'],np.arange(len(use)))
    p=stats.norm.sf(z*sign); return t,dict(variable=name,n_bins_tested=len(use),z=z,predicted_sign=sign,p_one_sided=p,pass_=bool(p<0.01 and z*sign>0))
res=[];tabs=[]
q=np.quantile(m.ztf_amp_r_mag,np.linspace(0,1,6));q[-1]+=1e-9
for a in [('amplitude','ztf_amp_r_mag',q,+1,None),('G','G',np.arange(12,20),-1,None),('logP','ztf_period_d',10**np.linspace(np.log10(0.05),np.log10(500),9),-1,10)]:
    t,r=run(*a);tabs.append(t);res.append(r)
T=pd.concat(tabs);T.to_csv('p3_bins.csv',index=False);R=pd.DataFrame(res);R.to_csv('p3_trend_tests.csv',index=False)
pd.set_option('display.width',200);print(T.round(4).to_string());print(R.to_string())
