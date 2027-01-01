"""Create a standalone HTML edition. Requires Node.js and KaTeX (0.16.47 as built)."""
from html import escape
from pathlib import Path
import json
import re
import subprocess
import sys
from sources import files, pages, refs, date, orcid, folder

expressions=[]
def add_math(text,display=False):
    index=len(expressions)
    expressions.append([text,display])
    return '@@math'+str(index)+'@@'
def rich(text):
    bits=text.split('$')
    assert len(bits)%2==1
    out=''.join(escape(s) if i%2==0 else add_math(s) for i,s in enumerate(bits))
    return re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',out)

title=escape(pages[0][0][1])
out=['''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="author" content="Dylan Taylor">
<meta name="citation_author" content="Taylor, Dylan">
<meta name="citation_title" content="'''+title+'''">
<title>'''+title+''' | Version 4.1</title>
<style>
:root{--accent:#106558;--ink:#17232e;--sub:#455c63;--line:#c9d7d6}
body{overflow-wrap:anywhere;margin:0 auto;max-width:46rem;padding:2rem 5% 5rem;background:white;color:var(--ink);font:1.12rem/1.58 Georgia,serif}
a{color:var(--accent);text-underline-offset:.17em}h1,h2{line-height:1.15;letter-spacing:-.025em}h1{font-size:clamp(2rem,5vw,2.8rem);margin:1rem 0}
h3{color:var(--accent);font:700 1.05rem/1.35 system-ui,sans-serif;margin-top:1.6rem}
header,details,table,.kicker,footer{font:.94rem/1.55 system-ui,sans-serif}header{margin:0 0 1.5rem}summary{cursor:pointer;font-weight:650;color:var(--accent)}
details{border-top:1px solid var(--line);border-bottom:1px solid var(--line);padding:1rem 0}li{margin-top:.35rem}
section{border-top:1px solid var(--line);margin-top:2rem;padding-top:.85rem;scroll-margin-top:.5rem}
.kicker,footer{color:var(--sub);display:flex;justify-content:space-between;font-size:.8rem;letter-spacing:.05em}
.block,.table{overflow-x:auto;padding:.3em 0}
math[display="block"]{min-width:max-content;margin:.45em auto}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}
th,td{padding:.45rem .65rem;text-align:right}th{color:white;background:var(--accent)}tr:nth-child(odd) td{background:#eff5f4}
td:first-child,th:first-child{text-align:left}footer{margin-top:2rem;border-top:1px solid var(--line);padding-top:1rem}
@media print{body{font-size:11pt;max-width:none;padding:0}.block,.table{overflow:visible}details,.kicker,footer{display:none}section{border:0;padding:0}h2,h3{break-after:avoid}tr,.block{break-inside:avoid}}
</style></head><body id="top"><main>
<div class="kicker">PREPRINT &nbsp; / &nbsp; MATHEMATICS <a href="paper.pdf">PDF · 61 pages</a></div>''']
toc=[]
for i,page in enumerate(pages,1):
    if i>1:
        key,heading=page[0]
        assert key=='head'
        part=heading.split('.')[0]
        num={'A':25,'B':26}.get(part) or int(part)
        if len(toc)<num:
            toc.append('<li><a href="#p%d">%s</a></li>'%(i,rich(('Appendix '+part+'. ' if part in ('A','B') else '')+heading.split('. ',1)[1])))
        out.append('<section id="p%d"><div class="kicker"><span>PDF &nbsp; / &nbsp; %02d</span><a href="#contents">Contents ↑</a></div>'%(i,i))
    for k,t in page:
        if k=='title':
            out.append('<h1>'+rich(t)+'</h1>')
        elif k=='auth':
            if orcid in t:
                out.append(rich(t).replace(orcid,'<a href="https://orcid.org/'+orcid+'">'+orcid+'</a>')+'<br>'+date+'</header>@@toc@@')
            else:out.append('<header><strong>'+rich(t)+'</strong><br>')
        elif k=='head':
            out.append('<h2>'+rich(t)+'</h2>')
        elif k=='sub':
            out.append('<h3>'+rich(t)+'</h3>')
        elif k=='eq':
            out.append('<div class="block">'+add_math(t,True)+'</div>')
        elif k=='tab':
            out.append('<div class="table"><table>')
            for n,row in enumerate(t):
                if n==0:out.append('<thead>')
                if n==1:out.append('</thead><tbody>')
                tag='th' if n==0 else 'td'
                out.append('<tr>'+''.join('<'+tag+'>'+rich(x)+'</'+tag+'>' for x in row)+'</tr>')
            out.append('</tbody></table></div>')
        else:
            url=refs.get(t[:3]) or files.get(t.strip('*'))
            line=rich(t)
            if url:line+=' <a href="'+url+'">Source</a>'
            if t.startswith('Version 4.1 revises'):
                aid='ARR-2026-2QKMHWYAZA9Q0SQG'
                line=line.replace(aid,'<a href="https://airr.science/papers/'+aid+'/">'+aid+'</a>')
            out.append('<p>'+line+'</p>')
    if i>1:out.append('</section>')
out.append('</main><footer>DYLAN TAYLOR &nbsp; / &nbsp; VERSION 4.1 <a href="#top">Top ↑</a></footer></body></html>')
assert len(toc)==26
js="""
import fs from 'node:fs';
const k = await import(process.argv[1]);
const runs = JSON.parse(fs.readFileSync(0,'utf8'));
const result = runs.map(([expr,displayMode]) => k.renderToString(expr,{output:'mathml',throwOnError:true,strict:'error',displayMode}));
process.stdout.write(JSON.stringify(result));
"""
data=subprocess.run(['node','--input-type=module','-e',js,sys.argv[1] if len(sys.argv)>1 else 'katex'],
                    input=json.dumps(expressions),text=True,stdout=subprocess.PIPE,check=True)
renders=json.loads(data.stdout)
document='\n'.join(out).replace('@@toc@@','<details id="contents"><summary>Contents · 24 sections and 2 appendices</summary><ol>'+''.join(toc)+'</ol></details>')
document=re.sub(r'@@math(\d+)@@',lambda m:renders[int(m.group(1))],document)
assert '@@' not in document and '<script' not in document and 'katex-error' not in document
(folder.parent/'paper.html').write_text(document,encoding='utf-8')
print('Typeset',len(renders),'expressions, including',sum(d for _,d in expressions),'displays.')
