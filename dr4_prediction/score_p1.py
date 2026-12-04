"""P1 (amendment 29 Nov): matched-pair McNemar test, DR4 phot_variable_flag == VARIABLE, candidate vs control.
Matching as registered: dr3_neighbourhood (probable_match first, then smallest angular_distance); stars absent from
dr3_neighbourhood use the registered 1-arcsec position fallback (control_pos1arcsec.csv, all within 0.23 arcsec)."""
import pandas as pd
from scipy.stats import binomtest
f=pd.read_csv('dr4_flags_raw.csv').sort_values(['sid','probable_match','angular_distance'],ascending=[True,False,True]).drop_duplicates('sid')
p=pd.read_csv('control_pos1arcsec.csv')
F=dict(zip(pd.concat([f.sid,p.sid]),pd.concat([f.phot_variable_flag,p.phot_variable_flag])))
c=pd.read_csv('control_list.csv');c['cand_flag']=c.paired_candidate.map(F);c['ctrl_flag']=c.control_source_id.map(F)
pv=c.cand_flag.eq('VARIABLE');cv=c.ctrl_flag.eq('VARIABLE')
b=int((pv&~cv).sum());k=int((~pv&cv).sum())
pval=binomtest(k,b+k,0.5,alternative='less').pvalue
out=dict(pairs=len(c),cand_var=int(pv.sum()),ctrl_var=int(cv.sum()),b=b,c=k,p=pval,
         ctrl_unmatched=int(c.ctrl_flag.isna().sum()),cand_unmatched=int(c.cand_flag.isna().sum()))
pd.Series(out).to_csv('p1_result.csv',header=['value']);c.to_csv('p1_pairs.csv',index=False);print(out)
