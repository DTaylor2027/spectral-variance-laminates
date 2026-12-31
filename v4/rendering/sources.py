"""Export the canonical text as math-enabled Markdown and LaTeX."""
from pathlib import Path
import re

def chunks(body):
    rows=[]
    for p in body.strip().split('\n'):
        if not p.strip():continue
        if p.startswith('|'):
            if not rows or rows[-1][0]!='tab':rows.append(('tab',[]))
            rows[-1][1].append(p.strip('|').split('|'))
        else:
            for tag,k in [('# ','title'),('## ','head'),('### ','sub'),('! ','eq'),('@','auth'),('','p')]:
                if p.startswith(tag):rows.append((k,p[len(tag):]));break
    return rows

folder=Path(__file__).resolve().parent
source=(folder/'paper.txt').read_text(encoding='utf-8')
pages=list(map(chunks,source.split('===')))
repo='https://github.com/DTaylor2027/spectral-variance-laminates/blob/main/'
refs={'[4]':repo+'spectral-variance-v2-dylan-taylor.md','[5]':repo+'comparison.md','[6]':'https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf'}
orcid='0009-0002-2407-2482'
date='Version 4 · 31 December 2026 · Preprint'
md=[]
tex=[r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{amsmath,amssymb,booktabs,graphicx,xcolor}
\usepackage[margin=24mm]{geometry}
\usepackage{microtype}
\usepackage{hyperref}
\definecolor{pine}{HTML}{106558}
\hypersetup{colorlinks=true,urlcolor=pine,linkcolor=pine,pdfauthor={Dylan Taylor},
  pdftitle={Spectral variance in three-dimensional hierarchical laminates, Version 4}}
\setlength{\parskip}{5pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{2em}
\setlength{\abovedisplayskip}{6pt}
\setlength{\belowdisplayskip}{6pt}
\newsavebox{\mathbox}
\newcommand{\displaylinefit}[1]{\par\begingroup
  \sbox{\mathbox}{$\displaystyle #1$}%
  \begin{center}\ifdim\wd\mathbox>\linewidth
  \resizebox{\linewidth}{!}{\usebox{\mathbox}}%
  \else\usebox{\mathbox}\fi\end{center}\endgroup}
\begin{document}"""]
def clean(s):
    for c,tag in [('−',r'$-$'),('γ',r'$\gamma$'),('§',r'\S{}'),('·',r'\textperiodcentered{}'),
                  ('×',r'$\times$'),('–','--'),('—','---'),('…',r'\ldots{}')]:
        s=s.replace(c,tag)
    s=re.sub(r'\*\*(.*?)\*\*',r'\\textbf{\1}',s)
    if s.startswith('['):
        s='{}'+s
    assert s.isascii() and s.count('$')%2==0 and s.count('{')==s.count('}'),s
    return s
for i,page in enumerate(pages):
    if i:tex.append(r'\clearpage')
    for k,t in page:
        if k=='title':
            md.append('# '+t)
            tex.append(r'\begin{center}{\LARGE\bfseries '+clean(t)+r'\par}\medskip')
        elif k=='auth':
            if orcid in t:
                url='https://orcid.org/'+orcid
                md.extend([t.replace(orcid,'['+orcid+']('+url+')'),'*'+date+'*'])
                tex.append(r'{\small '+clean(t).replace(orcid,r'\href{'+url+'}{'+orcid+'}')+r'\par\medskip\textit{'+clean(date)+r'}}\end{center}')
            else:
                md.append('**'+t+'**')
                tex.append(r'{\large '+clean(t)+r'\par}')
        elif k=='head':
            if 'continued' not in t:md.append('## '+t)
            tex.append(r'\section*{'+clean(t)+'}')
        elif k=='sub':
            md.append('### '+t)
            tex.append(r'\subsection*{\color{pine}'+clean(t)+'}')
        elif k=='eq':
            assert '$' not in t
            md.append('$$\n'+t+'\n$$')
            tex.append(r'\displaylinefit{'+clean(t)+'}')
        elif k=='tab':
            def barrow(x):return '| '+' | '.join(x)+' |'
            n=len(t[0])
            assert all(len(x)==n for x in t)
            md.append('\n'.join([barrow(t[0]),barrow(['---']+['---:']*(n-1))]+list(map(barrow,t[1:]))))
            rows=[r'\begin{center}\small\setlength{\tabcolsep}{5pt}',
                  r'\sbox{\mathbox}{\begin{tabular}{@{}l'+'r'*(n-1)+r'@{}}\toprule']
            for index,row in enumerate(t):
                rows.append(' & '.join(map(clean,row))+r' \\')
                if not index:rows.append(r'\midrule')
            tex.append('\n'.join(rows+[r'\bottomrule\end{tabular}}\ifdim\wd\mathbox>\linewidth\resizebox{\linewidth}{!}{\usebox{\mathbox}}\else\usebox{\mathbox}\fi\end{center}']))
        else:
            url=refs.get(t[:3])
            md.append(t+(' [Source]('+url+')' if url else ''))
            tex.append(clean(t)+(r' \href{'+url+'}{Source}' if url else ''))
tex.append(r'\end{document}')
for ext,rows in [('md',md),('tex',tex)]:
    out='\n\n'.join(rows)+'\n'
    (folder.parent/('paper.'+ext)).write_text(out,encoding='utf-8')
    assert out.count('Theorem 9.')==1 and out.count('Theorem 6.')>=1
    print(ext,len(out),'characters',out.count('$$')//2 if ext=='md' else out.count(r'\displaylinefit{'),'displays')

plain=[]
for index,page in enumerate(pages):
    if index:plain.append('')
    for k,t in page:
        if k=='tab': plain.append('\n'.join('  |  '.join(row) for row in t))
        elif k=='eq':plain.append('    '+t)
        else:
            plain.append(t.replace('**','')+('\n'+refs[t[:3]] if t[:3] in refs else ''))
            if k=='auth' and orcid in t:plain.append(date)
(folder.parent/'paper.txt').write_text('\n\n'.join(plain)+'\n',encoding='utf-8')
