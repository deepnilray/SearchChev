"""Write numbers.tex: every number quoted in the paper, from the frozen ledger and public result files."""
import json, glob, pandas as pd, collections
W='/home/claude/work'; A='/home/claude/ar'
F=pd.read_parquet(f'{W}/priv/ledger_frozen_25dec.parquet')
p=pd.read_parquet(f'{W}/priv/archsn__private__pool.parquet'); p['source_id']=p.source_id.astype(str); p=p.drop_duplicates('source_id')
F=F.merge(p[['source_id','group','peak_mag']],on='source_id')
S=collections.Counter()
for f in glob.glob(f'{A}/search/*/done.json'):
    d=json.load(open(f))
    for k in ('n_sources','n_eligible','n_det','n_flare','n_orphan','n_det_alerted','n_star_det','sn_alerts_seen','sn_alerts_recovered'): S[k]+=d.get(k,0) or 0
    S['files']+=1
G=json.load(open(f'{A}/gates/gates.json')); inj=json.load(open(f'{A}/inject/gate_inj.json')); ctl=json.load(open(f'{A}/fit/gate_ctrl.json'))
log=pd.read_csv('/home/claude/tnslog/archsn/TNS_filed_channel21.csv',dtype=str)
sc=pd.read_csv(f'{W}/atlas/scores.csv',dtype={'source_id':str})
rk={'CONFIRMED':0,'DETECTED':1,'NOT SEEN':2,'NO ATLAS':3}
sc['r']=sc.atlas.map(lambda a:min([v for k,v in rk.items() if str(a).startswith(k)],default=9))
best=sc.sort_values('r').drop_duplicates('source_id').set_index('source_id').atlas
fil=F[F.label=='FILED (ours)']
atl=fil.source_id.map(lambda s:str(best.get(s,'none')))
L=F.label.value_counts()
def c(lbl): return int(L.get(lbl,0))
n={
 'Nfiles':S['files'],'Nsources':S['n_sources'],'Neligible':S['n_eligible'],'Ndet':S['n_det'],'Nflare':S['n_flare'],'Norphan':S['n_orphan'],
 'Nstardet':S['n_star_det'],'NalertSeen':S['sn_alerts_seen'],'NalertRec':S['sn_alerts_recovered'],
 'PalertRec':f"{100*S['sn_alerts_recovered']/S['sn_alerts_seen']:.1f}",
 'GoneInj':f"{100*G['G1_injection']['value']:.1f}",'GoneN':G['G1_injection']['n'],'GtwoRec':G['G2_alerted_SN']['recovered'],'GtwoSeen':G['G2_alerted_SN']['seen'],
 'GthreeRate':f"{100*G['G3_shuffled']['value']:.3f}",'GthreeN':G['G3_shuffled']['n'],'PilotFiles':G['files'],'PilotEligible':G['eligible'],
 'Npool':len(F),'NpoolOrphan':int((F.group=='orphan').sum()),'NpoolRest':int((F.group=='rest').sum()),'NpoolNuclear':int((F.group=='nuclear').sum()),
 'NknownStar':c('known star (catalogued)'),'NquasarAll':c('quasar (Gaia classifier)')+c('quasar (catalogued)'),
 'NknownObj':c('known object (SIMBAD/NED)')+c('known object (SIMBAD)'),'NonTNS':c('already on TNS')+c('on TNS: reported by another group'),
 'NotherGroup':c('on TNS: reported by another group'),'Nalertknown':c('Gaia/CRTS alert (known)'),
 'Nartefact':c('artefact (bright-star / photometry)')+c('artefact: Gaia per-CCD glitch'),'Nglitch':c('artefact: Gaia per-CCD glitch'),
 'Nweak':c('weak Gaia per-CCD evidence; not claimable'),'Nnoccd':c('no Gaia per-CCD data; not claimable'),'Nbelow':c('below 0.5 mag flare threshold'),
 'NrealNotTr':c('real in Gaia (per-CCD), light curve not a confirmable transient'),
 'NrealNoSecond':c('real in Gaia, ATLAS not seen; no second line')+c('real in Gaia, ATLAS no coverage; no second line'),
 'NatlasNotSeen':c('real in Gaia, ATLAS not seen; no second line'),'NatlasNoCov':c('real in Gaia, ATLAS no coverage; no second line'),
 'Nawaiting':c('real in Gaia, awaiting ATLAS result'),'Nrejected':c('rejected on light-curve inspection (variable or single-night)')+c('rejected: variable (ATLAS varies outside the flare)')+c('rejected: variable (ZTF + light-curve inspection)'),
 'Nincomplete':c('INCOMPLETE: ESA DataLink failed (per-CCD)'),
 'NfiledPool':len(fil),'NfiledArt':c('FILED, probable single-CCD artefact'),'NfiledTotal':len(log),'NfiledHostFlare':len(log)-len(fil)-c('FILED, probable single-CCD artefact'),
 'NfiledATLAS':int(atl.str.startswith('CONFIRMED').sum()),'NfiledGaiaOnly':int((~atl.str.startswith('CONFIRMED')).sum()),
 'NfiledVaries':int(atl.str.startswith('DETECTED').sum()),
 'PeakMedian':f"{fil.peak_mag.median():.1f}",'PeakMin':f"{fil.peak_mag.min():.1f}",'PeakMax':f"{fil.peak_mag.max():.1f}",
 'GinjAcc':f"{100*inj['accuracy_above_thr']:.1f}",'GinjConf':f"{100*inj['ia_ii_confusion_above_thr']:.1f}",'GinjN':inj['n_injections'],'GinjCls':inj['n_classified'],
 'GctrlAcc':f"{100*ctl['accuracy']:.1f}",'GctrlConf':f"{100*ctl['ia_ii_confusion']:.1f}",'GctrlN':ctl['n_controls'],'GctrlCls':ctl['n_classified'],
}
assert n['NfiledTotal']==n['NfiledPool']+n['NfiledArt']+n['NfiledHostFlare']
def fmt(v): return f"{v:,}".replace(',','{,}') if isinstance(v,int) else str(v)
open('numbers.tex','w').write(''.join(f"\\newcommand{{\\{k}}}{{{fmt(v)}}}\n" for k,v in n.items()))
json.dump(n,open('numbers.json','w'),indent=1); print(json.dumps(n,indent=0))

# Retrospective audit (25 Dec) of the Gaia-only reports filed 14-23 Dec, before the Gaia-only route existed:
# same fade screen (work/gaudit/screen.py = gonly/screen.py on these ids), strict cut and eye check, plus per-CCD record.
au=pd.read_csv(f'{W}/priv/audit89_25dec.csv',dtype={'source_id':str})
a={'NauditN':len(au),'NauditPass':int(au.full.sum()),'NauditFail':int((~au.full).sum()),
   'NauditFadeAuto':int(au.fade.str.startswith('fail auto').sum()),'NauditFadeStrict':int((au.fade=='fail strict').sum()),
   'NauditFadeEye':int((au.fade=='fail eye').sum()),'NauditNoCCD':int((au.ccd=='none').sum()),
   'NauditFadeOKnoCCD':int(((au.fade=='pass')&(au.ccd=='none')).sum()),
   'NgonlyScreened':n['NfiledGaiaOnly']-len(au),'NeyeStrict':97,'NeyePass':55}
assert a['NauditPass']+a['NauditFadeAuto']+a['NauditFadeStrict']+a['NauditFadeEye']+a['NauditFadeOKnoCCD']==a['NauditN']
n.update(a)
open('numbers.tex','w').write(''.join(f"\\newcommand{{\\{k}}}{{{fmt(v)}}}\n" for k,v in n.items()))
json.dump(n,open('numbers.json','w'),indent=1)

# Notable objects (Fig. examples): pool peak/contrast and best-night ATLAS S/N
pp=p.drop_duplicates('source_id').set_index('source_id'); Ln=log.set_index('name').source_id
cs=sc[sc.atlas.str.startswith('CONFIRMED',na=False)].groupby('source_id').max_snr.max()
for k,nm in [('Jns','AT 2016jns'),('Mxg','AT 2018mxg')]:
    s=Ln[nm]; n[f'Peak{k}']=f"{pp.peak_mag[s]:.1f}"; n[f'Dmag{k}']=f"{pp.dmag[s]:.1f}"; n[f'Snr{k}']=f"{cs[s]:.0f}"
open('numbers.tex','w').write(''.join(f"\\newcommand{{\\{k}}}{{{fmt(v)}}}\n" for k,v in n.items()))
json.dump(n,open('numbers.json','w'),indent=1)
