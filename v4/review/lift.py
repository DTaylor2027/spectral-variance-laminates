"""Reconstruct physical trees for Theorem 15 with raw probabilities only.
No imports from the manuscript. Python 3.10+ with assertions enabled.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product

if not __debug__:raise RuntimeError('Run with assertions enabled')
f=F(1,2); ell=F(1,30)
axes=range(3)

# A leaf is its phase indicator. An interior node is an axis, raw left
# probability, and two subtrees. Build the physical tree top down.
def complete(H,p=f,i=0):
    if i==3:
        assert p==1
        return 1
    r=p+ell*(5+H[i])
    assert p<r<=1
    return (i,p/r,complete(H,r,i+1),0)

def level(x):
    h=(x,-2*x,x)
    k=(-2*x,x,x)
    return (0,f,(2,F(2,3),complete(h),complete(k)),
                (1,F(2,3),complete((x,x,-2*x)),complete(k)))

def uniform(trees):
    n=len(trees)
    if n==1:return trees[0]
    j=n//2
    return (0,F(j,n),uniform(trees[:j]),uniform(trees[j:]))

def build(m):
    ts=[]
    for j in range(1,m+1):
        u=F(j,40*m)
        for a,b in product((-1,1),repeat=2):
            x=a*(1+2*b*u-u*u)/(8*(1+u*u))
            ts.append(level(x))
    return uniform(ts)

# Reconstruct each subtree's volume fraction from the leaves. Do not
# pass prescribed fields or local fractions to the calculation below.
def fractions(t):
    if isinstance(t,int):return (F(t),)
    k,r,l,h=t
    assert 0<r<1
    v=fractions(l);w=fractions(h)
    return (r*v[0]+(1-r)*w[0],k,r,v,w)

def measure(m):
    root=fractions(build(m))
    assert root[0]==f
    law=defaultdict(F);leaves=0;selected=0;changes=0
    def visit(t,W,mass):
        nonlocal leaves,selected,changes
        p=t[0]
        P=tuple(((1-f)/3-u)/ell for u in W)
        if len(t)==1:
            leaves+=1
            M=tuple(p*(u-(1-f)/3) for u in W)
            if p:
                selected+=1
                H=tuple(x/ell for x in M)
                assert H==tuple(-x for x in P)
                key=tuple(sum(v**k for v in H) for k in (3,5,7))
                law[key]+=mass/f
            return M,sum(v*v for v in M),F(0)
        _,axis,r,t1,t2=t
        def child(v,a):
            W1=tuple(W[i]+(v[0]-p)*(i==axis) for i in axes)
            return visit(v,W1,a*mass)
        A,X1,Y1=child(t1,r);B,X2,Y2=child(t2,1-r)
        mean=tuple(r*x+(1-r)*y for x,y in zip(A,B))
        H=tuple(u/(ell*p) for u in mean)
        assert sum(H)==0
        assert min(a+b for a,b in zip(P,H))>=0
        if t1[0]==t2[0]:
            assert p==f and P==(5,5,5)
            assert A[axis]==B[axis] and max(abs(z) for z in H)<F(11,40)
            if A!=B:changes+=1
        else:
            assert t2[0]==0
            assert all(x/(ell*t1[0])==h for x,h in zip(A,H))
        # Expected squared norm of M and of its normal Haar projection.
        extra=r*(1-r)*(A[axis]-B[axis])**2
        return mean,r*X1+(1-r)*X2,r*Y1+(1-r)*Y2+extra
    mean,x,y=visit(root,(F(0),)*3,F(1))
    X,Y=x/f,y/f
    assert mean==(0,0,0)
    assert X==F(1,9600) and Y==F(1,57600)
    assert X/ell**2==F(3,32) and Y/ell**3==F(15,32)
    assert changes==12*m and selected==16*m and leaves==64*m
    assert len(law)==4*m and set(law.values())=={F(1,4*m)}
    assert all(len({a[i] for a in law})==4*m for i in axes)
    print(m,leaves,selected,changes,len(law),X,Y)

if __name__=='__main__':
    for row in ('.835849 -.97500756 .33508076 3.478905 1.056841',
                '1.674442 -2.0733084 .457883 14.523175 1.103646'):
        h,K,b,g,s=map(F,row.split())
        pi=lambda z:K-b*z+g/(h+z)**2
        assert pi(0)<5 and s*F(11,40)<f and pi(f/s)>F(11,40)
    print("m leaves selected changed_Q_splits distinct_triples X Y")
    for m in (1,2,3,7,43,200):measure(m)
