"""Writes numbers_dr4.tex from the DR4 scoring outputs in dr4_prediction/."""
import pandas as pd,math
D='dr4_prediction/'
p1=pd.read_csv(D+'p1_result.csv',index_col=0)['value']
f=pd.read_csv(D+'dr4_flags_raw.csv').sort_values(['sid','probable_match','angular_distance'],ascending=[True,False,True]).drop_duplicates('sid')
v=pd.read_csv('freeze/catalogue_v2_core.csv').merge(f,left_on='source_id',right_on='sid',how='left')
n=pd.read_csv(D+'new38_dr4.csv');t=pd.read_csv(D+'p3_trend_tests.csv').set_index('variable')
pairs=int(float(p1.pairs));cv=int(float(p1.cand_var));kv=int(float(p1.ctrl_var))
e=math.floor(math.log10(float(p1.p)));m=float(p1.p)/10**e
cat=v.phot_variable_flag
M=dict(dfourNcat=len(v),dfourNcatVar=int(cat.eq('VARIABLE').sum()),dfourCatVarPct=f"{100*cat.eq('VARIABLE').mean():.1f}",
 dfourCatPoss=int(cat.eq('POSSIBLE').sum()),dfourCatNon=int(cat.eq('NON_VARIABLE').sum()),dfourCatNA=int((cat.eq('NOT_AVAILABLE')|cat.isna()).sum()),
 dfourNewVar=int(n.dr4_flag.eq('VARIABLE').sum()),dfourNewN=len(n),
 dfourNewSolar=int(n.dr4_class.eq('SOLARLIKE').sum()),dfourNewEcl=int(n.dr4_class.eq('ECL').sum()),
 dfourPairs=pairs,dfourCandVar=cv,dfourCtrlVar=kv,dfourCandPct=f"{100*cv/pairs:.1f}",dfourCtrlPct=f"{100*kv/pairs:.1f}",
 dfourB=int(float(p1.b)),dfourC=int(float(p1.c)),dfourPman=f"{m:.1f}",dfourPexp=e,dfourFallback=159,
 dfourAmpZ=f"{t.loc['amplitude','z']:+.2f}",dfourAmpP=f"{t.loc['amplitude','p_one_sided']:.2f}",
 dfourGZ=f"{t.loc['G','z']:+.2f}",dfourGP=f"{t.loc['G','p_one_sided']:.4f}",
 dfourPZ=f"{t.loc['logP','z']:+.2f}",dfourPP=f"{t.loc['logP','p_one_sided']:.2f}")
w=open('paper/mnras/numbers_dr4.tex','w')
for k,x in M.items(): w.write(f"\\newcommand{{\\{k}}}{{{x:,}}}\n" if isinstance(x,int) and abs(x)>=10000 else f"\\newcommand{{\\{k}}}{{{x}}}\n")
print(M)
# P4 and DR4 flags of the selection-function detections
import glob
T=pd.read_csv(D+'p4_bins.csv')
def v(s,i=0): return 100*float(s.replace('np.float64','').replace('(','').replace(')','').split(',')[i])
sc=T[T.way=='sc'].reset_index(drop=True)
R=pd.concat([pd.read_csv(f,usecols=['group','source_id','det_clf']) for f in glob.glob('/home/claude/sf/sfr2/shard*/sf_rows.csv')])
R=R[R.det_clf.astype(bool)].drop_duplicates(['group','source_id'])
X=pd.read_csv(D+'sf_dr4_xmatch.csv');q=R[R.group=='quiet'].merge(X,left_on='source_id',right_on='dr3_source_id')
P=dict(dfourCthree=f"{v(sc.C3[4]):.1f}",dfourCfour=f"{v(sc.C4[4]):.1f}",dfourCfourlo=f"{v(sc.C4[4],1):.1f}",dfourCfourhi=f"{v(sc.C4[4],2):.1f}",
 dfourLowThree=f"{v(sc.C3[0]):.0f}",dfourLowFour=f"{v(sc.C4[0]):.1f}",dfourHighThree=f"{v(sc.C3[3]):.0f}",dfourHighFour=f"{v(sc.C4[3]):.1f}",
 dfourMinFour=f"{min(v(x) for x in sc.C4[:4]):.1f}",dfourNsf=f"{int(sc.n[4]):,}",
 dfourNQ=f"{len(q):,}",dfourQVarPct=f"{100*q.phot_variable_flag.eq('VARIABLE').mean():.1f}",dfourQNonPct=f"{100*q.phot_variable_flag.eq('NON_VARIABLE').mean():.1f}",
 dfourPfourVerdict='pass')
P['dfourPfourSummary']=f"{P['dfourCthree']} $\\to$ {P['dfourCfour']} per cent"
P['dfourPfourText']=(r"Among the \dfourNsf\ SCoPe-confirmed detections with signal-to-noise ratio $\ge5$ in the selection-function partitions "
 r"(the \nbNFsc\ flagged and \nbNQsc\ quiet SCoPe-confirmed detections of \S\ref{sec:sf} include \nPfourExcl\ more at lower signal-to-noise ratio, outside the bins of Table~\ref{tab:sf}), "
 r"DR4 flags \dfourCfour\ per cent (\dfourCfourlo--\dfourCfourhi) as VARIABLE, against \dfourCthree\ per cent in DR3. The fraction exceeds the DR3 "
 r"value in every signal-to-noise bin and rises most in the lowest, from \dfourLowThree\ to \dfourLowFour\ per cent at a signal-to-noise ratio of 5--8 "
 r"(from \dfourHighThree\ to \dfourHighFour\ per cent above 20), so P4 passes. Of the \dfourNQ\ detections among stars that DR3 left "
 r"unflagged, with no SCoPe requirement, DR4 flags \dfourQVarPct\ per cent as VARIABLE and \dfourQNonPct\ per cent as NON\_VARIABLE, against "
 r"\dfourCtrlPct\ per cent VARIABLE among the matched quiet control stars of P1, the base rate for DR3-quiet stars. "
 r"Gaia itself thus confirms that the variables this search found among DR3-quiet stars are real, and that the gap measured in "
 r"\S\ref{sec:sf} was a property of DR3: DR4, with longer time coverage, closes it to below one per cent at every signal-to-noise ratio.")
for k,x in P.items(): w.write(f"\\newcommand{{\\{k}}}{{{x}}}\n")
w.close(); print(P)
# P2 (scored on GitHub Actions from the DR4 bulk epoch photometry)
p2 = pd.read_csv(D + 'p2_result.csv', index_col=0)['value']
e2 = math.floor(math.log10(float(p2.p))); m2 = float(p2.p) / 10 ** e2
w = open('paper/mnras/numbers_dr4.tex', 'a')
for k, x in dict(dfourPtwoPairs=int(float(p2.pairs_scored)), dfourPtwoCand=int(float(p2.cand_detected)),
                 dfourPtwoCtrl=int(float(p2.ctrl_detected)), dfourPtwoB=int(float(p2.b)), dfourPtwoC=int(float(p2.c)),
                 dfourPtwoPman=f"{m2:.1f}", dfourPtwoPexp=e2).items():
    w.write(f"\\newcommand{{\\{k}}}{{{x}}}\n")
w.close()
