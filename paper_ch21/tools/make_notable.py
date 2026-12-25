"""table_notable.tex: the three typed objects (BP/RP fit, pre-registered Delta chi^2 >= 25 and absolute-magnitude rules)
and the two strongest ATLAS confirmations. M uses the host-subtracted Gaia G peak, the fitted redshift and H0=70, Om=0.3."""
import sys,numpy as np,pandas as pd
sys.path.insert(0,'../archsn'); import lcfit
from astropy.cosmology import FlatLambdaCDM
C=FlatLambdaCDM(H0=70,Om0=0.3); W='/home/claude/work/'
L=pd.read_csv('../archsn/TNS_filed_channel21.csv',dtype=str).set_index('name').source_id
fits=pd.read_csv(W+'priv/results__fit__fits_targets.csv',dtype={'source_id':str})
fam=lambda t:'II' if t.startswith('II') else t
def peak(n):
    s=int(L[n]); g=lcfit.light_curve(s,lcfit.file_for(s)); g=g[g.band=='g']
    i=g.flux.idxmax(); t0=g.mjd[i]; q=g[(g.mjd<t0-60)|(g.mjd>t0+400)]
    host=np.median(q.flux) if len(q)>=5 else 0.0; return 25.6874-2.5*np.log10(g.flux[i]-host)
rows=[]
for n in ['AT 2016jmh','AT 2016jmf','AT 2017kjk']:
    f=fits[fits.tns_name==n].sort_values('chi2'); b=f.iloc[0]; o=f[f.type.map(fam)!=fam(b.type)].iloc[0]
    m=peak(n); rows.append(f"{n} & {fam(b.type)} & {b.snr:.0f} & {o.chi2-b.chi2:.0f} ({fam(o.type)}) & {b.z:.2f} & {m:.1f} & ${m-C.distmod(b.z).value:.1f}$ \\\\")
open('table_notable.tex','w').write(r"""\begin{table}
\caption{Candidate types from the epoch BP/RP spectra. S/N is the transient detection significance in the spectra, $\Delta\chi^2$ the margin over the best other family (named), $z$ the fitted redshift (grid step 0.03; none of the three has a host redshift), $m_G$ the host-subtracted Gaia peak and $M_G$ the implied peak absolute magnitude ($H_0=70$, $\Omega_\mathrm{m}=0.3$, no $K$-correction).}
\label{tab:types}
\centering\footnotesize
\begin{tabular}{llrlrrr}
\toprule
Object & Type & S/N & $\Delta\chi^2$ & $z$ & $m_G$ & $M_G$\\
\midrule
"""+'\n'.join(rows)+"\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
print('\n'.join(rows))
