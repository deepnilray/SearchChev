"""Builds searchchev_newast.tex (Elsevier elsarticle, New Astronomy) from ../mnras/searchchev_mnras.tex."""
t=open('../mnras/searchchev_mnras.tex').read()
abs_=t[t.index('\\begin{abstract}'):t.index('\\end{abstract}')+14]
kw=t[t.index('\\begin{keywords}')+16:t.index('\\end{keywords}')].strip()
kw=' \\sep '.join(k.strip() for k in kw.split('--'))
body=t[t.index('\\end{keywords}')+14:t.index('\\end{document}')]
for s in ['\\bsp','\\label{lastpage}']: body=body.replace(s,'')
body=body.replace('\\section*{Conflicts of interest}\nThe author declares no conflicts of interest.\n','')
decl=r"""\section*{Declaration of competing interest}
The author declares that he has no known competing financial interests or personal relationships that could have
appeared to influence the work reported in this paper.

\section*{Funding}
This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

\section*{CRediT authorship contribution statement}
\textbf{Deepnil Ray:} Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation,
Writing -- original draft, Writing -- review \& editing, Visualization, Project administration.

\section*{Declaration of generative AI and AI-assisted technologies in the manuscript preparation process}
During the preparation of this work the author used Claude (Anthropic) to write and run analysis code and to draft and
edit the text, as described in the Method section. After using this tool, the author reviewed and edited the content as
needed and takes full responsibility for the content of the published article.

"""
a=body.index('\\section*{Acknowledgements}'); b=body.index('\\begin{thebibliography}')
ai=decl[decl.index('\\section*{Declaration of generative AI'):]
decl=decl[:decl.index('\\section*{Declaration of generative AI')]
body=body[:a]+decl+body[a:b]+ai+body[b:]
pre=r"""\documentclass[preprint,12pt,authoryear]{elsarticle}
\usepackage[T1]{fontenc}
\usepackage{mathptmx}
\usepackage{graphicx}
\usepackage{amsmath,amssymb}
\usepackage{url}
\usepackage[hidelinks]{hyperref}
\providecommand{\farcs}{\mbox{\ensuremath{.\!\!^{\prime\prime}}}}
\input{numbers.tex}
\input{numbers_b.tex}
\input{numbers_inj.tex}
\input{numbers_dr4.tex}
\input{numbers_extra.tex}
\journal{New Astronomy}
\begin{document}
\begin{frontmatter}
\title{Variable stars hidden in Gaia DR3: an independent search of 13.9 million stars in ZTF finds \nnAB\ periodic
variables, \nnew\ of them new}
\author[ash,nor]{Deepnil Ray\corref{cor1}}
\ead{deepnil.ray_ug2025@ashoka.edu.in}
\cortext[cor1]{Corresponding author.}
\affiliation[ash]{organization={Ashoka University}, addressline={Rajiv Gandhi Education City}, city={Sonipat},
  postcode={131029}, state={Haryana}, country={India}}
\affiliation[nor]{organization={The NoRCEL Institute}, country={United Kingdom}}
"""
open('searchchev_newast.tex','w').write(pre+abs_+"\n\\begin{keyword}\n"+kw+"\n\\end{keyword}\n\\end{frontmatter}\n"+body+"\\end{document}\n")
