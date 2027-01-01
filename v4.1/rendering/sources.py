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
repo='https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/'
refs={'[4]':repo+'spectral-variance-v2-dylan-taylor.md','[5]':repo+'comparison.md','[6]':'https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf'}
orcid='0009-0002-2407-2482'
files={'v4/research/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/verify.py', 'v4/research/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/audit.py', 'v4/continuation/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/verify.py', 'v4/continuation/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/audit.py', 'v4/classic/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/verify.py', 'v4/classic/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/audit.py', 'v4/review/compare.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/compare.py', 'v4/review/additional-check/orthant.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/additional-check/orthant.py', 'v4/research/transfer.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/transfer.py', 'v4/run_checks.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/run_checks.py', 'v4/SHA256SUMS': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/SHA256SUMS', 'spectral-variance-v2-dylan-taylor.pdf': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.pdf', 'spectral-variance-v2-dylan-taylor.md': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.md', 'comparison.md': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/comparison.md', 'spectral-variance-v2-replication.tar.gz': 'https://github.com/DTaylor2027/spectral-variance-laminates/releases/download/v2/spectral-variance-v2-replication.tar.gz'}
date='Version 4.1 · 1 January 2027 · Preprint'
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
  pdftitle={Spectral variance in three-dimensional hierarchical laminates, Version 4.1}}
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
def clean(s,display=False):
    if re.fullmatch('[a-f0-9]{40}|[a-f0-9]{64}',s):
        return r'{\footnotesize\texttt{'+s+'}}'
    if not display:s='$'.join(k if i%2 else k.replace('_',r'\_') for i,k in enumerate(s.split('$')))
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
            tex.append(r'\displaylinefit{'+clean(t,True)+'}')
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
            url=refs.get(t[:3]) or files.get(t.strip('*'))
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
