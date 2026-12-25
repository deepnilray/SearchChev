"""Appendix table and public CSV: every channel-21 TNS report with its route (from the frozen ledger, ATLAS scores and the 25 Dec audit)."""
import pandas as pd
W='/home/claude/work'
F=pd.read_parquet(f'{W}/priv/ledger_frozen_25dec.parquet');F['source_id']=F.source_id.astype(str)
log=pd.read_csv('../archsn/TNS_filed_channel21.csv',dtype=str)
sc=pd.read_csv(f'{W}/atlas/scores.csv',dtype={'source_id':str})
conf=set(sc[sc.atlas.str.startswith('CONFIRMED',na=False)].source_id)
au=pd.read_csv(f'{W}/priv/audit89_25dec.csv',dtype={'source_id':str}).set_index('source_id')
lab=F.set_index('source_id').label
def route(s):
    if s not in lab: return 'H'
    if lab[s].startswith('FILED, probable'): return 'X'
    if s in conf: return 'A'
    if s in au.index: return 'E' if au.full[s] else 'e'
    return 'G'
log['route']=log.source_id.map(route)
log['name'].str.replace('AT ','').to_frame().assign(route=log.route).to_csv('../archsn/TNS_filed_channel21_routes.csv',index=False)
print(log.route.value_counts().to_dict())
cells=[f"{n.replace('AT ','')}\\,{r}" for n,r in zip(log.name,log.route)]
rows=[' & '.join(cells[i:i+7]+['']*(7-len(cells[i:i+7])))+' \\\\' for i in range(0,len(cells),7)]
open('table_names.tex','w').write("""\\begin{table*}
\\caption{The \\NfiledTotal{} channel-21 TNS reports (AT prefix omitted), each followed by its route: A, confirmed by ATLAS; G, Gaia-only route applied before filing; E and e, Gaia-only reports filed before that route existed that meet it (E) or do not meet it (e) in the retrospective audit (Section~\\ref{sec:audit}); H, host-flare pass (Section~\\ref{sec:results}); X, probable single-CCD artefact. A machine-readable copy is \\texttt{archsn/TNS\\_filed\\_channel21\\_routes.csv} in the repository.}\\label{tab:names}
\\centering\\footnotesize
\\begin{tabular}{lllllll}
"""+'\n'.join(rows)+"\n\\end{tabular}\n\\end{table*}\n")
