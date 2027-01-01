from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import re,sys,math
root=Path('/System/Library/Fonts/Supplemental')
for name,filename in [('r','STIXTwoText'),('i','STIXTwoText-Italic'),('b','Times New Roman Bold'),('a','Arial'),('ab','Arial Bold'),('u','/Library/Fonts/Arial Unicode')]:
    fm.registerFont(TTFont(name,str(root/(filename+'.ttf'))))
def width(txt,font,size):return fm.stringWidth(txt,font,size)
ink='#17232E';teal='#106558';gray='#485C65';line='#BBCBC9';light='#EDF5F3'
W,H=A4;left=61;wid=W-2*left
class Box:
    def __init__(self,w=0,items=None,up=0,dn=0):
        self.w=w;self.items=items or [];self.up=up;self.dn=dn
    def add(self,b,x=None,y=0):
        if x==None:x=self.w
        self.items.extend((x+dx,y+dy,f,s,t) for dx,dy,f,s,t in b.items)
        self.w=max(self.w,x+b.w)
        self.up=max(self.up,b.up+y)
        self.dn=max(self.dn,b.dn-y)
    def bar(self,x,y,w,ht):
        self.items.append((x,y,None,w,ht))
    def draw(self,c,x,y,col):
        c.setFillColor(HexColor(col))
        for dx,dy,f,s,t in self.items:
            if f is None:c.rect(x+dx,y+dy,s,t,stroke=0,fill=1)
            else:
                c.setFont(f,s);c.drawString(x+dx,y+dy,t)
def txt(t,f,s):
    b=Box()
    for ch in t:
        font=f
        if ord(ch) not in fm.getFont(f).face.charWidths:font='u'
        if ord(ch) not in fm.getFont(font).face.charWidths:
            if ch=='⟨':ch='〈'
            elif ch=='⟩':ch='〉'
            else: raise ValueError((ch,ord(ch),t))
        if b.items and b.items[-1][2]==font:
            a=b.items.pop();b.items.append((*a[:4],a[-1]+ch))
        else:b.items.append((b.w,0,font,s,ch))
        b.w+=width(ch,font,s)
    b.up=.708*s;b.dn=.212*s
    return b
sym=dict(rho='ρ',succ='≻',epsilon='ε',ldots='…',otimes='⊗',pm='±',eta='η',Delta='Δ',Gamma='Γ',Pi='Π',Psi='Ψ',beta='β',cdot='·',chi='χ',delta='δ',ell='ℓ',gamma='γ',ge='≥',le='≤',ne='≠',nu='ν',omega='ω',phi='φ',pi='π',preceq='≼',prod='∏',succeq='≽',sum='∑',tau='τ',theta='θ',top='⊤',xi='ξ',infty='∞',langle='⟨',rangle='⟩')
sym.update({'emptyset':'∅','varphi':'φ','alpha':'α','|':'‖','subseteq':'⊆','setminus':'∖','to':'→','bigotimes':'⊗','in':'∈','int':'∫','lambda':'λ',',':' ',' ':' '})
class Math:
    def __init__(self,t,display=False):
        self.tokens=re.findall(r'\\[a-zA-Z]+|\\.|.',t)
        self.display=display
    def pop(self):
        while self.tokens and self.tokens[0]==' ':self.tokens.pop(0)
        return self.tokens.pop(0) if self.tokens else None
    def atom(self,s,roman=False):
        ch=self.pop()
        if ch=='{':return self.row(s,True,roman)
        if ch is None:raise ValueError('missing atom')
        if ch.startswith('\\'):
            k=ch[1:]
            if k=='mathbf':return txt(self.pop(),'b',s)
            if k=='mathbb':
                assert self.pop()=='Z'
                return txt('ℤ','r',s)
            if k in ('left','right'):return self.atom(s)
            if k in ('rm','text','operatorname','mathcal'):
                return self.atom(s,True)
            if k in ('frac','binom'):
                sz=s*.91
                a,b=self.atom(sz),self.atom(sz)
                m=max(a.w,b.w)+.28*s
                v=Box(m)
                v.add(a,(m-a.w)/2,.38*s+a.dn)
                v.add(b,(m-b.w)/2,.12*s-b.up)
                if k=='frac':v.bar(0,.24*s,m,.05*s)
                else:
                    y=Box();p=txt('(','r',s*1.65)
                    y.add(p,0,-s*.16);y.add(v);y.add(txt(')','r',s*1.65),y.w,-s*.16);v=y
                return v
            if k in ('quad','qquad'):return Box(s*(1 if k=='quad' else 1.65))
            if k in ('bar','widehat','dot','sqrt'):
                a=self.atom(s)
                if k=='sqrt':
                    b=Box();b.add(txt('√','u',s*1.02))
                    b.bar(b.w-.03*s,a.up+.09*s,a.w+.13*s,.045*s)
                    b.add(a);b.up+=.14*s;return b
                if k=='bar':a.bar(0,a.up+.055*s,a.w,.046*s)
                elif k=='dot':a.add(txt('·','b',s),(a.w-.23*s)/2,a.up-.17*s)
                else:a.add(txt('^','r',s*.85),(a.w-.35*s)/2,.29*s)
                a.up+=.10*s
                return a
            if k=='liminf':return txt(' lim inf ','r',s)
            if k in ('inf','sin','cos','det','exp','max','liminf','log','min','dim'):
                return txt(' '+k+' ','r',s)
            ch=sym[k]
        if ch in ['∏','∑','∫']:
            d=1.18 if self.display else 1.0
            v=Box();v.add(txt(ch,'u',s*d),.04*s,-.09*s);v.w+=s*.06;return v
        ch={'-':'−',"'":'′'}.get(ch,ch)
        if ch in ['=','≥','≤','≠','≽','≼','>','<','∈']:pad=.185 if self.display else .105
        elif ch in ['+','−','·']:pad=.102 if self.display else .045
        else:pad=0
        v=Box(s*pad)
        f='i' if not roman and ch.isalpha() and len(ch)==1 and ch.isascii() else 'r'
        v.add(txt(ch,f,s))
        v.w+=pad*s
        if ch==',':v.w+=.15*s
        if f=='i':v.w+=.045*s
        return v
    def row(self,s,close=False,rom=False):
        r=Box()
        while self.tokens:
            if self.tokens[0]=='}':
                assert close
                self.tokens.pop(0);return r
            if self.tokens[0]==' ':self.tokens.pop(0);continue
            if self.tokens[0]=='\\rm':self.tokens.pop(0);rom=True;continue
            if self.tokens[0] in ('^','_'):
                x=r.w
                while self.tokens and self.tokens[0] in ('^','_'):
                    op=self.pop()
                    a=self.atom(.71*s)
                    r.add(a,x,.44*s if op=='^' else -.26*s)
            else:r.add(self.atom(s,rom))
        assert not close
        return r
def m(t,s,display=False):
    return Math(t,display).row(s)
def rich(t,s,font='r'):
    parts=re.split(r'(\$[^$]+\$|\*\*.+?\*\*| +)',t)
    out=[];v=Box()
    for p in parts:
        if not p:continue
        if p.startswith('$'):v.add(m(p[1:-1],s*.976))
        elif p.startswith('**'):
            for j,w in enumerate(p[2:-2].split(' ')):
                if j:out.append(v);v=Box()
                v.add(txt(w,'b',s))
        elif p.isspace():
            if v.w:out.append(v)
            v=Box()
        else:v.add(txt(p,font,s))
    if v.w:out.append(v)
    return out
def lines(text,size,space=wid,f='r'):
    L=[];v=Box();sp=size*.241
    for b in rich(text,size,f):
        if b.w>space+.2:raise ValueError(('wide',text,b.w))
        if v.w and v.w+sp+b.w>space:
            L.append(v);v=Box()
        if v.w:v.w+=sp
        v.add(b)
    if v.w:L.append(v)
    return L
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
def layout(rows,sz):
    z=[];y=0;prev=''
    for typ,t in rows:
        if typ=='title':
            for title in ['Spectral variance in three-dimensional','hierarchical laminates']:
                v=txt(title,'b',26.1)
                z.append((v,0,y+20,ink));y+=29
            y+=8
        elif typ=='auth':
            v=txt(t,'ab' if prev=='title' else 'a',12.4 if prev=='title' else 9.4)
            z.append((v,0,y+9,teal if prev=='title' else gray));y+=16
        elif typ=='head':
            fs=19.5
            v=txt(t,'b',fs)
            if v.w>wid:v=txt(t,'b',fs*wid/v.w)
            z.append((v,0,y+15,ink));y+=28
        elif typ=='sub':
            if y:y+=5
            v=txt(t,'ab',10.9)
            z.append((v,0,y+9,teal));y+=18
        elif typ=='eq':
            ss=sz*1.055;b=m(t,ss,True)
            if b.w>wid:b=m(t,ss*(wid-1)/b.w,True)
            y+=4 if prev!='eq' else 2
            z.append((b,(wid-b.w)/2,y+b.up,ink))
            y+=b.up+b.dn+8
        elif typ=='p' and re.fullmatch('[0-9a-f]{40}|[0-9a-f]{64}',t):
            z.append((txt(t,'a',10.3),0,y+7.2,gray))
            y+=24
        elif typ=='p':
            ss=sz if not t.startswith('[') else sz*.92
            for b in lines(t,ss):
                b.up=max(ss*.74,b.up);b.dn=max(ss*.23,b.dn)
                z.append((b,0,y+b.up,ink))
                y+=max(1.405*ss,b.up+b.dn+ss*.21)
            y+=8.2
        elif typ=='tab':
            st=10.1
            for _ in range(20):
                cells=[[lines(s,st,900,'ab' if j==0 else 'a')[0] for s in row] for j,row in enumerate(t)]
                w=[max(v.w for v in col)+17 for col in zip(*cells)]
                if sum(w)<=wid:break
                st-=.22
            yy=20.8
            w=[q+(wid-sum(w))/len(w) for q in w]
            y+=3
            for j,row in enumerate(cells):
                z.append((None,0,y,teal if not j else light if j%2==1 else '#F7F9F9'))
                x=0
                for i,b in enumerate(row):
                    z.append((b,x+8 if not i else x+w[i]-b.w-8,y+13.7,'#FFFFFF' if not j else ink))
                    x+=w[i]
                y+=yy
            y+=11
        prev=typ
    return z,y
def textline(c,t,f,size,x,y,color=teal):
    c.setFont(f,size);c.setFillColor(HexColor(color));c.drawString(x,y,t)
def pages(source,dest,subset=None):
    contents=source.split('===')
    import os
    os.environ['SOURCE_DATE_EPOCH']='1798804800'
    c=Canvas(str(dest),pagesize=A4,pageCompression=1,invariant=1)
    c.setCreator('Version 4.1 manuscript renderer')
    c.setSubject('Preprint. Version 4.1, 1 January 2027. Spectral measures and attainable states in composite materials.')
    c.setKeywords('hierarchical laminates, spectral variance, first-hit laws, arithmetic tensor geometry')
    c.setTitle('Spectral variance in three-dimensional hierarchical laminates | Version 4.1')
    c.setAuthor('Dylan Taylor')
    for j,part in enumerate(contents,1):
        if subset and j not in subset:continue
        rows=chunks(part)
        c.bookmarkPage('p%d'%j)
        c.addOutlineEntry(rows[0][1],'p%d'%j)
        textline(c,'DYLAN  TAYLOR     /     MATHEMATICS', 'ab',8.3,left,H-39)
        right='VERSION 4.1     •     01 JAN 2027'
        textline(c,right,'ab',8.3,W-left-width(right,'ab',8.3),H-39,gray)
        c.setStrokeColor(HexColor(line));c.setLineWidth(.65)
        c.line(left,H-50,W-left,H-50)
        c.line(left,53,W-left,53)
        textline(c,'SPECTRAL VARIANCE     /     PREPRINT','ab',8.0,left,36,gray)
        textline(c,'%02d     /     %02d'%(j,len(contents)),'ab',8.5,W-left-45,36)
        sz=12.4
        while True:
            z,y=layout(rows,sz)
            if y<702 or sz<9.25:break
            sz-=.14
        print('page',j,round(sz,2),round(y,1),'max width',round(max(b.w+x for b,x,_,_ in z if b),2))
        assert y<710 and all(x>=-.2 and x+b.w<wid+.5 for b,x,_,_ in z if b)
        for box,x,dy,color in z:
            if box is None:
                c.setFillColor(HexColor(color));c.rect(x+left,H-68-dy-20.8,wid,20.8,stroke=0,fill=1)
            else:box.draw(c,x+left,H-68-dy,color)
        if j==1:c.linkURL('https://orcid.org/0009-0002-2407-2482',(left+212,H-165,W-left,H-145),relative=0)
        if rows[0][1].startswith('24. '):
            links=[(dy,box.items[0][-1]) for box,x,dy,col in z if box and box.items[0][-1] in ('[4]','[5]','[6]')]
            assert len(links)==3
            for (a,_),b,file in zip(links,[links[1][0],links[2][0]],['spectral-variance-v2-dylan-taylor.md','comparison.md']):
                c.linkURL('https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/'+file,(left,H-68-b+12,W-left,H-68-a+10),relative=0)
            c.linkURL('https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf',(left,H-68-y+7,W-left,H-68-links[2][0]+10),relative=0)
        files={'v4/research/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/verify.py', 'v4/research/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/audit.py', 'v4/continuation/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/verify.py', 'v4/continuation/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/audit.py', 'v4/classic/verify.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/verify.py', 'v4/classic/audit.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/audit.py', 'v4/review/compare.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/compare.py', 'v4/review/additional-check/orthant.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/additional-check/orthant.py', 'v4/research/transfer.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/transfer.py', 'v4/run_checks.py': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/run_checks.py', 'v4/SHA256SUMS': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/SHA256SUMS', 'spectral-variance-v2-dylan-taylor.pdf': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.pdf', 'spectral-variance-v2-dylan-taylor.md': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.md', 'comparison.md': 'https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/comparison.md', 'spectral-variance-v2-replication.tar.gz': 'https://github.com/DTaylor2027/spectral-variance-laminates/releases/download/v2/spectral-variance-v2-replication.tar.gz'}
        for b,x,dy,col in z:
            if b:
                label=''.join(str(it[-1]) for it in b.items)
                if label in files:
                    c.linkURL(files[label],(left+x,H-68-dy-3,left+x+b.w,H-68-dy+11),relative=0)
                if label=='Scope and conventions':
                    c.linkURL('https://raw.githubusercontent.com/openai/math/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=2',(left,H-68-dy-3,left+b.w,H-68-dy+10),relative=0)
        c.showPage()
    c.save()
if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    src=(folder/'paper.txt').read_text(encoding='utf-8')
    pages(src,folder.parent/'paper.pdf')
