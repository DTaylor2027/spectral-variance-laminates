"""Standalone audit of Theorem 13. Python 3.10+, standard library.
No manuscript routines, saved coefficients, partitions or floating point.
Start with no arguments for a full run or pass chart names for development.
"""
from fractions import Fraction as R
from math import comb, lcm, gcd, prod
from functools import lru_cache
from itertools import product
import sys
if not __debug__: raise RuntimeError("Run with assertions enabled")

# For x >= 0, N(x)/Q(x) bounds log(1+x) above. Neither a shift nor a
# numerical enclosure of a logarithmic constant occurs here.
Q=(1716,5544,6930,4200,1260,168,7)
N=(0,1716,4686,4730,2154,R(2136,5),R(283,10),R(1,7))
def majorant():
    rem=[R(0)]*14
    for i,a in enumerate(N):
        for j,b in enumerate(Q):
            if i+j:
                rem[i+j-1]+=(i-j)*a*b
                rem[i+j]+=(i-j)*a*b
    for i,a in enumerate(Q):
        for j,b in enumerate(Q):rem[i+j]-=a*b
    assert N[0]==0 and min(Q)>0 and rem==[0]*13+[1]

# Sparse rational polynomials with a common positive denominator.
class Poly:
    def __init__(self,terms,den=1):
        terms={i:x for i,x in terms.items() if x}
        assert den>0
        g=gcd(den,*terms.values()) if den>1 else 1
        self.terms=terms if g==1 else {i:x//g for i,x in terms.items()}
        self.den=den//g
    def __neg__(self):return Poly({j:-x for j,x in self.terms.items()},self.den)
    def __add__(self,t):
        t=coerce(t)
        den=lcm(t.den,self.den)
        r,s=den//self.den,den//t.den
        vals={j:r*x for j,x in self.terms.items()}
        for j,y in t.terms.items():vals[j]=vals.get(j,0)+s*y
        return Poly(vals,den)
    __radd__=__add__
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return t+(-self)
    def __mul__(self,t):
        t=coerce(t)
        vals={}
        for (a,b,c),x in self.terms.items():
            for (d,e,f),y in t.terms.items():
                j=(a+d,b+e,c+f)
                vals[j]=vals.get(j,0)+x*y
        return Poly(vals,self.den*t.den)
    __rmul__=__mul__
    def __pow__(self,k):
        assert isinstance(k,int) and k>=0
        ans=coerce(1)
        for i in range(k):ans=ans*self
        return ans
def coerce(t):
    if isinstance(t,Poly):return t
    assert isinstance(t,(int,R))
    return Poly({(0,0,0):t.numerator},t.denominator)
one=coerce(1)
a,v,c=(Poly({j:1}) for j in [(1,0,0),(0,1,0),(0,0,1)])
half=R(1,2)
def settings(g):
    # h, K, b, gamma, s, C
    return tuple(map(R,('0.835849 -0.97500756 0.33508076 3.478905 1.056841 1.34992' if g else
                        '1.674442 -2.0733084 0.457883 14.523175 1.103646 1.208735').split()))
def domain(name,s):
    # xi=(x/l,y,w), in decreasing order on the image. No R permutation.
    if name=='G0':return (a*(1-v)*half+v,1-v,a*half,c*a*half)
    if name=='G1':return ((1+v+a*v)*half,one,(1+a*v+a*a*v)*half,c*(1-a*v)*half)
    if name=='G2':return ((1+a+a*v)*half,a,(1+v+a*v*v)*half,c*(1-v)*half)
    y=(int(name[1])+a)*half
    w=c*(y if name[1]=='0' else 1-y)
    if name[2]=='N':return (y*(1+(s-1)*v),one,y,w)
    return (s*y*(1-v)+v,1-v,y,w)

def kernels(x,t,delta,h,K,b,gamma):
    # z=x/t and r=z+delta/t. Homogenize the cap minus the diagonal score.
    ht=h*t;V=x+ht
    q=sum(d*x**j*ht**(6-j) for j,d in enumerate(Q))
    n=sum(d*x**j*ht**(7-j) for j,d in enumerate(N))
    D=V**2*q
    A=D*((1-b/3)*x**3+(K-1)*x**2*t)+(2*gamma/h)*t**2*V**2*(x*q-n)
    B=-D*((3-b)*x**2+2*(K-1)*x*t)-(2*gamma/h)*x*t**2*V*q
    B-=2*delta*((K*t+(1-b)*x)*D+gamma*t**3*q)
    E=D*(2*x+2*delta-t)
    return D,A,B,E

def build(name):
    g=name[0]=='G'
    h,K,b,gamma,s,C=settings(g)
    x,l,y,w=domain(name,s)
    # z_i=X_i/t_i. The first adjusted eigenvalue r_1 is x/l in G,
    # y in the near S chart and x/(s*l) in the far S chart.
    X=[u*(1/s) for u in (x,y,w)]
    delta=[(s-1)*u for u in X]
    if not g:delta[0]=y*l-X[0] if name[2]=='N' else coerce(0)
    raw=[kernels(u,t,d,h,K,b,gamma) for u,t,d in zip(X,[l,one,one],delta)]
    D,A,B,E=zip(*raw)
    mass=X[0]+l*(X[1]+X[2])
    const=C*l**3*prod(D)
    lin=[];quad=[]
    for i,f in enumerate([one,l,l]):
        other=prod(D[j] for j in range(3) if j!=i)
        const+=f**3*A[i]*other
        lin.append(f**2*B[i]*other*mass)
        quad.append(f*E[i]*other*mass**2)
    # Coefficients in ordinary powers 1,u,u^2 on the simplex edge.
    for i,j in ([(0,1),(0,2),(1,2)] if g else [(0,1),(0,2)]):
        yield str(i+1)+str(j+1),(const+lin[j]+quad[j],lin[i]-lin[j]-2*quad[j],quad[i]+quad[j])

# Map each cube coordinate x to y/(1+y), multiply through by (1+y)^d.
# Coefficients are in ordinary powers of the nonnegative variables.
@lru_cache(None)
def matrix(n,op):
    d=n-1
    if op=='start':
        return [[(i,comb(d-i,j-i)) for i in range(j+1)] for j in range(n)]
    # Half intervals correspond to substitutions y/(2+y) and 1+2y
    # in the current orthant variable. Clear (2+y)^d on the first.
    if op=='left':
        return [[(i,comb(d-i,j-i) << (d-j)) for i in range(j+1)] for j in range(n)]
    assert op=='right'
    return [[(i,comb(i,j) << j) for i in range(j,n)] for j in range(n)]
def transform(A,shape,axis,op):
    n=shape[axis]; stride=prod(shape[axis+1:])*3
    W=matrix(n,op)
    out=[0]*len(A)
    for j in range(0,len(A),stride*n):
        for p in range(j,j+stride):
            values=A[p:p+n*stride:stride]
            out[p:p+n*stride:stride]=[sum(values[i]*w for i,w in row) for row in W]
    return out
def tables(P):
    d=tuple(1+max(j[i] for p in P for j in p.terms) for i in range(3))
    den=lcm(*(p.den for p in P))
    A=[p.terms.get(j,0)*(den//p.den) for j in product(*(range(k) for k in d)) for p in P]
    for axis in range(3):A=transform(A,d,axis,'start')
    return [x//(z) for z in (gcd(*A),) for x in A],d
def admissible(A):
    for i in range(0,len(A),3):
        p,q,r=A[i:i+3]
        if p<=0 or p+q+r<=0:return False
        if q<0 and q+2*r>0 and 4*p*r<=q*q:return False
    return True
def visit(A,d,path=''):
    if admissible(A):return 1,len(path)
    if len(path)>=43: raise ArithmeticError('Unresolved box '+path)
    axis=(1,0,2)[len(path)%3]
    p,x=visit(transform(A,d,axis,'left'),d,path+'0')
    q,y=visit(transform(A,d,axis,'right'),d,path+'1')
    return p+q,max(x,y)
def main(names):
    majorant()
    all_names='S0N S0F S1N S1F G0 G1 G2'.split()
    count=total=0
    for name in (names or all_names):
        assert name in all_names
        for edge,P in build(name):
            A,d=tables(P)
            num,depth=visit(A,d)
            print(name,edge,'degrees',*(x-1 for x in d),'boxes',num,'depth',depth,flush=True)
            count+=1;total+=num
    if not names:assert count==17
    print('complete',count,'cases',total,'boxes')
if __name__=='__main__':main(sys.argv[1:])
