"""Finite rational diagnostics for §§3, 4, 6 and 8. Uses no manuscript code."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product
if not __debug__: raise RuntimeError("Use assertions")
A=(300697515814690524910451772936271,300697515814690524910451772946274)
B=(200671270828257148674892970854720,200671270828257148674892970864721)
l,r=map(F,('0.3848490693458982','0.3848490693458983'))
assert F('2.0067127082825714')**2 < l*l*F('3.0069751581469053')**3
assert A[0]>3*10**32
assert l*l < F(B[0]**2*10**32,A[1]**3) < F(B[1]**2*10**32,A[0]**3) < r*r < F(4,27)
# Version 2 §4 gives the A and B intervals. Check the staircase weights separately.
n=10000
weights=[F(3*j,(n+j-1)*(n+j)) for j in range(1,n//2)]
weights.extend(F(3*(n-j),(n+j)*(n+j-2)) for j in range(1,1+n//2))
assert len(weights)==9999 and min(weights)>0 and sum(weights)==1
a,b=F(1,5),F(23,100)
assert 19500*a*a+11200*a-2245>0
assert (6500*b**3+5600*b*b-2245*b+99)/(11250*(1+b)) < -F(3,1000)
print('Version 2: coarse interval insufficient, full endpoints pass, weights sum to one, angular coefficient passes')
# Independent 72-place numerical check, complementary to research/transfer.py.
with localcontext() as ct:
    ct.prec=72
    D=Decimal
    def coeff(k,C):
        k=D(k)
        return 2*(1+2*k)/((1+k)**2*(27*D(C)).sqrt())
    g=coeff('.056841','1.34992')
    s=coeff('.103646','1.208735')
    def rhs(x,r):
        u=min(D(1)/6,11*r*x.sqrt()/3)
        t=1+u-(2*u-3*u*u).sqrt()
        return s*t*t.sqrt()
    def zero(f):
        a,b=D(0),D(1)
        assert f(a)>0 and f(b)<0
        for _ in range(210):
            m=(a+b)/2
            if f(m)>0:a=m
            else:b=m
        return (a+b)/2
    for name,x,expected in [('G',g,33032085305561933543),('S',s,34700465467242140466),
          ('example',zero(lambda r:rhs(D('1e-7'),r)-r),33284674984621726342),
          ('crossing',zero(lambda x:rhs(x,g)-g),19891624906524)]:
        assert int(x*10**20)==expected
        print(name,format(x,'.25f'))
I=range(3)
def mat(f):return tuple(tuple(f(i,j) for j in I) for i in I)
def mul(a,b):return mat(lambda i,j:sum(a[i][k]*b[k][j] for k in I))
def plus(*terms):return mat(lambda i,j:sum(t[i][j] for t in terms))
def sc(s,a):return mat(lambda i,j:s*a[i][j])
def sub(a,b):return plus(a,sc(-1,b))
def tr(a,*terms):
    for b in terms:a=mul(a,b)
    return sum(a[i][i] for i in I)
def positive(a):
    # Strict symmetric diagonal dominance and positive diagonal.
    return all(a[i][i]>sum(abs(a[i][j]) for j in I if j!=i) for i in I)
def avg(w,X):return plus(*(sc(v,x) for v,x in zip(w,X)))
def W(P,H):return tr(plus(P,sc(F(1,3),H)),H,H)
ell=F(1,30)
H=sc(F(1,80),((2,-1,5),(-1,1,-2),(5,-2,-3)))
V=sc(F(1,90),((4,1,-3),(1,-2,3),(-3,3,-2)))
Z=sc(F(1,11),((11,2,-3),(2,9,4),(-3,4,14)))
eye=mat(lambda i,j:F(i==j))
cnt=0
for (m,n),t,raw,pair,cuts in product([((1,0,0),1),((1,2,2),3),((4,-4,7),9)],[-1,0,1],
    [F(1,3),F(3,5)],[(F(0),F(1,4)),(F(1,5),F(1,4)),(F(1,4),F(1,4))],
    [(F(1),F(1,3)),(F(1,7),F(2,3)),(F(1,13),F(1))]):
    N=mat(lambda i,j:F(m[i]*m[j],n*n))
    r=[raw,1-raw]
    p=sum(x*y for x,y in zip(r,pair))
    w=[x*y/p for x,y in zip(r,pair)]
    P=plus(sc((1-p)/(3*ell),eye),sc(2,V))
    Q=plus(P,H)
    J=sc(p,H)
    D=plus(Q,sc(p/ell,N))
    assert tr(N)==1 and mul(N,N)==N and tr(D)==1/ell and positive(D)
    Ps=[plus(P,sc((p-u)/ell,N)) for u in pair]
    Fs=[sc(t*w[1],V),sc(-t*w[0],V)]
    Hs=[plus(H,f) for f in Fs]
    Js=[sc(x,y) for x,y in zip(pair,Hs)]
    Qs=[plus(x,y) for x,y in zip(Ps,Hs)]
    assert avg(w,Hs)==H and avg(r,Js)==J
    assert all(positive(q) for q in Qs)
    d=sum(v*(u-p)**2 for u,v in zip(pair,r))/(p*ell)
    assert sub(Q,avg(w,Qs))==sc(d,N)
    C=(sum(v*tr(N,j,j) for v,j in zip(r,Js))-tr(N,J,J))/(p*ell)
    G=sum(v*tr(plus(D,sc(F(1,3),f)),f,f) for v,f in zip(w,Fs))
    assert C>=0 and C+sum(v*W(x,y) for v,x,y in zip(w,Ps,Hs))-W(P,H)==G
    assert all(plus(D,f)==plus(q,sc(u/ell,N)) for f,q,u in zip(Fs,Qs,pair))
    residual=F(0)
    for v,j,u in zip(r,Js,pair):
        R=sub(sub(j,J),sc(u-p,Z))
        residual+=v*tr(R,R,N)/(p*ell)
    assert C==2*(tr(Z,P,H)-sum(v*tr(Z,x,y) for v,x,y in zip(w,Ps,Hs)))-d*tr(Z,Z,N)+residual
    # Rebuild the intermediate physical nodes and disintegrate the raw law.
    mass=[v/b for v,b in zip(r,cuts)]
    mass=[v/sum(mass) for v in mass]
    total=F(0); returned=[F(0),F(0)]
    for i,(h,b) in enumerate(zip(mass,cuts)):
        probs=[b*(i==j)+(1-b)*r[j] for j in range(2)]
        for j in range(2):returned[j]+=h*probs[j]
        pi=sum(v*u for v,u in zip(probs,pair))
        Ji=avg(probs,Js)
        Pi=plus(P,sc((p-pi)/ell,N))
        assert avg(probs,Ps)==Pi and pi==(1-b)*p+b*pair[i]
        total+=h*(tr(N,Ji,Ji)-tr(N,J,J))
        if pi:
            Qi=plus(Pi,sc(1/pi,Ji))
            assert positive(Qi)
            total+=h*(sum(v*tr(N,j,j) for v,j in zip(probs,Js))-tr(N,Ji,Ji))
        else:assert Ji==sc(0,eye)
    assert returned==r and total==C*p*ell
    cnt+=1
print(cnt,'physical splits with cuts passed all identities')
