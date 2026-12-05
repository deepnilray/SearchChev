"""Writes numbers_extra.tex: numbers quoted in the text that earlier were typed by hand. Run from the repository root."""
import pandas as pd, re
D = 'dr4_prediction/'
b = pd.read_csv(D + 'p3_bins.csv')
g = b[b.variable == 'G']
nmatch = int(g['count'].sum()); nvar = int(g['sum'].sum())
lo = 100 * b.frac.min(); hi = 100 * b.frac.max()
gl = ', '.join(('100' if f == 1 else f'{100*f:.1f}') for f in g.frac)
n = pd.read_csv(D + 'new38_dr4.csv'); cls = n.dr4_class.fillna('none')
cat = pd.read_csv('release_v11/zenodo/catalogue_v2.csv')
nv = pd.read_csv('release_v11/zenodo/new_variables_v2.csv')
ea = nv[nv.type == 'EA']
orbit = ea.loc[ea.period_d.idxmax()].period_d; short = ea.loc[ea.period_d.idxmin()].period_d
bb = pd.read_csv('paper/v2/b_bins.csv'); sn = bb[bb['var'] == 'amp_over_err']
nums = open('paper/mnras/numbers_b.tex').read()
def mac(k): return int(re.search(r'\\newcommand\{\\%s\}\{([\d,]+)\}' % k, nums).group(1).replace(',', ''))
p2 = pd.read_csv(D + 'p2_result.csv', index_col=0)['value']
M = dict(ndepMatched=f'{nmatch:,}', ndepVarPct=f'{100*nvar/nmatch:.1f}', ndepBinMin=f'{lo:.0f}', ndepBinMax=f'{hi:.0f}',
         ngseq=gl, ndepStars=f"{int(len(pd.read_csv(D+'prediction_candidates.csv'))):,}",
         ndepNewV=str(int((nv.batch == 'v1').sum())), nbatchStars=f"{len(cat)-len(pd.read_csv(D+'prediction_candidates.csv')):,}",
         nDetOrbit=f'{orbit:.1f}', nDetShort=f'{short:.3f}',
         ndfourPtwoPct=f"{100*float(p2.cand_detected)/float(p2.pairs_scored):.0f}",
         ndfourS=str(int(cls.eq('S').sum())), ndfourYSO=str(int(cls.eq('YSO').sum())), ndfourELL=str(int(cls.eq('ELL').sum())),
         ndfourNone=str(int(cls.eq('none').sum())),
         nSNsumF=f"{int(sn.F_all.sum()):,}", nSNsumQ=f"{int(sn.Q_all.sum()):,}",
         nPgtTwoHundred=str(int((cat.period_d > 200).sum())),
         nPfourExcl=str(mac('nbNFsc') + mac('nbNQsc') - int(pd.read_csv(D + 'p4_bins.csv').query("way=='sc' and lo==5 and hi>1e8").n.iloc[0])))
with open('paper/mnras/numbers_extra.tex', 'w') as w:
    for k, v in M.items(): w.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print(M)
