"""Build table_filed.tex (appendix table of filed objects) from the local verification products."""
import csv, json, io, subprocess
W = '/tmp/w'
filed = list(csv.DictReader(open(f'{W}/filed69.csv')))
hz = {r['name']: r for r in csv.DictReader(open(f'{W}/hostz69.csv'))}
xp = {r['name']: r['xp_verdict'] for r in csv.DictReader(open(f'{W}/xp_filed69.csv'))}
ccd = {}
for l in open(f'{W}/ccd36.jsonl'):
    if l.startswith('{'):
        d = json.loads(l); ccd[d['name']] = d['ccd_verdict']
nuc = subprocess.run(['git', '-C', '/home/claude/searchchev', 'show', 'FETCH_HEAD:nuclear/summary.csv'],
                     capture_output=True, text=True).stdout
lab = {}
for r in csv.DictReader(io.StringIO(nuc)):
    k = [c for c in r if c.lower() in ('object', 'tns_name', 'name')][0]
    lab[r[k]] = r['label']
short = {'off-nuclear (see sncheck)': 'off-nuc.', 'ambiguous nuclear transient': 'amb.\\ nuclear',
         'nuclear, SN-consistent': 'nuc.\\ SN-cons.', 'AGN flare': 'flare, AGN host', 'insufficient data': 'insuff.',
         'strong TDE candidate': 'TDE cand.'}
xps = {'XP_CONFIRMED': 'conf.', 'XP_WEAK': 'weak', 'XP_NOT_SEEN': 'not seen', 'XP_NO_DATA': 'no data', 'NO_FILE': '--'}
ccs = {'CCD_REAL_ORPHAN': 'real (orphan)', 'CCD_REAL': 'real', 'CCD_WEAK': 'weak', 'CCD_NO_DATA': 'no data', 'CCD_GLITCH': 'glitch'}
zs = {'SDSS spec': 'S', '6dF spec': '6', 'GLADE+ spec': 'Gs', '2MRS spec': '2', 'LAMOST spec': 'L',
      'GLADE+ photo': 'Gp', 'SDSS photo': 'Sp'}
art = {'AT 2016jml', 'AT 2015hn', 'AT 2017kjt', 'AT 2015ho'}
rows = []
for r in filed:
    n = r['tns_name']; h = hz.get(n, {})
    z = f"{float(h['z']):.4f}\\,({zs.get(h['z_src'], '?')})" if h.get('z') else '--'
    L = short.get(lab.get(n, ''), '--')
    if n in ('AT 2017kje', 'AT 2017kjm'): L = 'strong phot.\\ SN'
    if n in art: L = 'prob.\\ single-CCD art.'
    rows.append((n, r['source_id'], r['peak_date_utc'][:10], z, xps.get(xp.get(n, ''), '--'), ccs.get(ccd.get(n, ''), '--'), L))
for n, s, note in [('AT 2018mwx', '4429354559246595328', 'ZTF: appeared'), ('AT 2014im', '3838523288755504128', 'XP+CCD conf.'),
                   ('AT 2014in', '6563382276570147968', 'XP+CCD conf.')]:
    rows.append((n, s, '--', '--', 'conf.' if 'XP' in note else '--', 'real' if 'CCD' in note else '--', note))
out = ["\\begin{longtable}{llcllll}",
       "\\caption{The \\NfiledHostFlare{}+\\NfiledPool{} channel-21 objects reported to the TNS. Peak = date of the brightest Gaia transit (UTC). Host redshift source: S/Sp SDSS spectroscopic/photometric, 6 6dFGS, 2 2MRS, L LAMOST, Gs/Gp GLADE+ spectroscopic/photometric. XP and CCD give the verdicts of the epoch BP/RP and per-CCD checks (Section~\\ref{sec:ladder}); `--' means not run. Label is the nuclear-classifier label (Section~\\ref{sec:nuclear}) for the host-flare sample; the labels of the pool filings follow the final type fit (\\TBD).}\\label{tab:filed}\\\\",
       "\\hline TNS name & Gaia DR4 source\\_id & Peak & $z$ (src) & XP & CCD & Label\\\\ \\hline\\endfirsthead",
       "\\hline TNS name & Gaia DR4 source\\_id & Peak & $z$ (src) & XP & CCD & Label\\\\ \\hline\\endhead",
       "\\hline\\endfoot"]
for r in rows:
    out.append(' & '.join(r) + ' \\\\')
out.append('\\end{longtable}')
open('/home/claude/searchchev/paper_ch21/table_filed.tex', 'w').write('\n'.join(out) + '\n')
print(len(rows))
