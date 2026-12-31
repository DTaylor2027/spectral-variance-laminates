"""Sanity checks that complement the global polynomial proofs and analytic arguments."""
from algebra import *
from surface import setup, cases
from verify import profiles,ratios
from instances import case
from pathlib import Path
import re
if not __debug__:raise RuntimeError('Assertions required')
def check(mode,z,T,Q):
    h,K,b,g,C=map(F,profiles[mode])
    k=ratios[mode];s=1+k;lam=s*s/(1+2*k)
    Z=diag(z);H=add(Z,scale(-1,T))
    assert tr(H)==0
    r=[s*x for x in z]
    if mode=='S':r[0]=max(z[0],r[1])
    R=diag(r);D=add(R,scale(-1,Z))
    u=[r[i]-z[i] for i in I];d=[T[i][i] for i in I]
    L=[K+(1-b)*x+g/(h+x)**2 for x in z]
    def frozen(V,a):return 2*tr(V,Q,H)-tr(V,V,Q)/a
    E=diag([x*x+2*x*y-(x+y)**2/lam for x,y in zip(z,u)])
    assert all(E[i][i]>=0 for i in I)
    assert frozen(R,lam)-frozen(Z,1)==-2*tr(D,Q,T)+tr(Q,E)
    # Undifferentiated and differentiated scalar potential terms cancel.
    lhs=tr(H,H)-tr(H,Z,H)-tr(H,H,Z)+tr(H,Z,Z)+2*tr(D,Q,T)
    rhs=sum((x-y)**2-(x-y)*(2*x*(x-y)-x*x)+2*v*y*(l-y)
            for x,y,v,l in zip(z,d,u,L))
    rhs+=2*sum((1-r[i]-r[j])*T[i][j]**2 for i,j in combinations(I,2))
    assert lhs==rhs
    t=(2+k)/(3*(1+k))
    assert 0<t<1 and -F(8,9)+(8+4*k)/3*t-2*(1+k)*t*t==2*k*k/(9*(1+k))
for m in 'SG':
    h,K,b,g,C=map(F,profiles[m]);k=ratios[m];s=1+k
    z,T,*_=case(m,*map(F,cases[m]))
    Q,_,_=setup(m)
    check(m,[x/s for x in z],scale(1/s,T),Q)
    # Singular optimizer with nonzero perturbation on support and M_33>0.
    # P=pi(z) on its positive block, P_33=pi(0)+1 makes z_3=0 optimal.
    for xi in [['.57','.54','0'],['.78','.52','0'],['.5','.5','0'],['.7','0','0']]:
        z=[F(v)/s for v in xi]
        d=sum(z)/3
        T=diag([d]*3)
        pi=lambda x:K-b*x+g/(h+x)**2
        P=diag([pi(x)+(x==0) for x in z])
        Q=add(P,diag([x-d for x in z]))
        positive(Q)
        check(m,z,T,Q)
    print(m,'actual hit and four singular cases verified')
assert 1003**200<2*1000**200 and 3**5<2**8
assert 450-6-F(15900,985)>427
print('ATG finite example verified')
here=Path(__file__).resolve().parent
A=(here/'verify.log').read_text().splitlines()
B=(here/'audit.log').read_text().splitlines()
assert len(A)==len(B)==17
assert sum(int(re.search(r'\], \((\d+),',l)[1]) for l in A)==287
assert sum(int(l.split()[-1]) for l in B)==242
assert [tuple(map(int,re.findall(r'\d+',l)[:3])) for l in A]==[tuple(map(int,re.findall(r'\d+',l)[:3])) for l in B]
assert [l.split()[0] for l in A]==[l.split()[0] for l in B]
print('Both sets of 17 chart and edge checks accounted for')
