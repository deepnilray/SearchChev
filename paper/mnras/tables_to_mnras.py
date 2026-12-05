"""Convert the AASTeX deluxetable files written by the analysis scripts into MNRAS tables (run before LaTeX).
usage: python tables_to_mnras.py ../v2  (reads table_*.tex, table.tex there; writes m_*.tex here)"""
import re, sys, os
SRC = sys.argv[1]
def arg(s, i):
    """s[i] == '{' -> (content, index after the closing brace)."""
    d = 0
    for j in range(i, len(s)):
        d += s[j] == '{'; d -= s[j] == '}'
        if d == 0: return s[i + 1:j], j + 1
    raise ValueError('unbalanced')
def convert(t, star=False):
    m = re.search(r'\\begin\{deluxetable\*?\}', t); spec, k = arg(t, m.end())
    cap, _ = arg(t, t.index('\\tablecaption') + len('\\tablecaption'))
    head, _ = arg(t, t.index('\\tablehead') + len('\\tablehead'))
    head = re.sub(r'\\colhead\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}', r'\1', head)
    body = t[t.index('\\startdata') + len('\\startdata'):t.index('\\enddata')].strip()
    com = ''
    if '\\tablecomments' in t:
        c, _ = arg(t, t.index('\\tablecomments') + len('\\tablecomments')); com = '\n\\begin{flushleft}\\footnotesize ' + c + '\n\\end{flushleft}'
    env = 'table*' if star else 'table'
    return (f'\\begin{{{env}}}\n\\centering\n\\small\n\\setlength{{\\tabcolsep}}{{4pt}}\n\\caption{{{cap}}}\n\\begin{{tabular}}{{{spec}}}\n\\hline\n{head} \\\\\n\\hline\n'
            f'{body}\n\\hline\n\\end{{tabular}}{com}\n\\end{{{env}}}\n')
for f in ('table_sn.tex', 'table_pa.tex', 'table_class.tex'):
    open('m_' + f, 'w').write(convert(open(os.path.join(SRC, f)).read()))
rows = open(os.path.join(SRC, 'table.tex')).read().strip()
rows = '\n'.join(sorted(rows.splitlines(), key=lambda l: float(l.split('&')[4])))   # Table A1 sorted by period
open('m_newtable.tex', 'w').write(open('m_newtable_head.tex').read().replace('\\input{m_table.tex}', rows))
for f in ('numbers.tex', 'numbers_b.tex', 'numbers_inj.tex'):
    open(f, 'w').write(open(os.path.join(SRC, f)).read())
print('ok')
