"""Primal and dual enclosures. Standard-library Python 3.9+ with assertions."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import json

if not __debug__:raise RuntimeError('Enable assertions')
getcontext().prec=32
def dec(x):return D(x.numerator)/D(x.denominator)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sq(x):return dot(x,x)
def qr(A,q,v):
    return sum(x*(a-vv)**2 for a,x,vv in zip(A,q,v))
def mul(t,v):return [t*x for x in v]
def pairs(v):return [sum(v)-x for x in v]
def shifted(a,b):return [x-y for x,y in zip(a,b)]
def scale(A,q,v):
    return dot([x*y for x,y in zip(A,q)],v)/dot(mul(1,q),[x*x for x in v])
def ray(t):
    return [F(1),t,-t/(1+t)]
def normal(t):
    return [t*t, F(1),(1+t)**2]
def G(A,q,label):
    # Unknown scale on the boundary ray. For G2 solve the first-order
    # equation in the remaining one-dimensional ratio by rational bisection.
    def sign(t):
        v=ray(t);r=scale(A,q,v)
        u=mul(r,v)
        return q[1]*(u[1]-A[1])-q[2]*(u[2]-A[2])/(1+t)**2
    if label=='G2':
        l,h=F(1,4),F(3,4)
        assert sign(l)<0<sign(h)
        for j in range(72):
            m=(l+h)/2
            if sign(m)<0:l=m
            else:h=m
        t=(l+h)/2
    else:t=F(1)
    v=ray(t)
    u=mul(scale(A,q,v),v)
    n=normal(t)
    w=mul(-dot(n,A)/sum(x*x/y for x,y in zip(n,q)),n)
    assert sum(u)>=0 and sum(u)**2>=sq(u)
    assert sum(w)>=0 and sum(w)**2>=2*sq(w)
    return u,w
def S(A,q,label):
    v=list(map(F,([1,-1,1] if label=='S1' else [1,1,-1])))
    u=mul(scale(A,q,v),v)
    w=[x*(y-a) for a,x,y in zip(A,q,u)]
    assert min(pairs(u))>=0 and min(sum(w)/2-x for x in w)>=0
    return u,w
def gains():
    data=json.load(open('paths.json'))['paths']
    assert len(data)==5
    for row in data:
        label=row['id']
        H,Q,Z=[list(map(F,row[k])) for k in ['H','Q','z']]
        assert sum(H)==0 and min(Q)>0
        A=[h-F(1,2) for h in H]
        u,w=(G if label[0]=='G' else S)(A,Q,label)
        primal=qr(A,Q,u)
        dual=-2*dot(A,w)-sum(v*v/q for v,q in zip(w,Q))
        assert 0<=primal-dual<F('1e-38')
        original=qr(H,Q,Z)
        assert original>primal and dual>=0
        print(label,'gain',dec(original-primal),'gap',dec(primal-dual))
        print('  trial W',*[round(dec(v+F(1,2)),11) for v in u])
def constants():
    for mode,k,B,old,c in [('S','.0185','1.25125','1.2531357075','.34397093552928'),
                           ('G','.0106','1.36512','1.3658515755','.32939184854757')]:
        k,B,old,c=map(F,[k,B,old,c])
        lam=1+k*k/(1-2*k)
        adj=B*lam*lam
        assert 4/(27*old)<c*c<4/(27*adj)<(c+F('1e-14'))**2
        print(mode,'lambda',lam,'effective C',adj,dec(adj),'coefficient',dec(4/(27*adj)).sqrt())
if __name__=='__main__':
    constants()
    gains()
