"""Exact diagnostic for orthant.py. Not a substitute for the full-domain run."""
from fractions import Fraction as F
from itertools import product
from math import prod
import orthant as o
if not __debug__:raise RuntimeError('Run without -O')

def literal(name,edge,args):
    a,v,c,u=args
    G=name.startswith('G')
    if G:
        h,K,b,g,k,cap=map(F,'.835849 -.97500756 .33508076 3.478905 .056841 1.34992'.split())
    else:
        h,K,b,g,k,cap=map(F,'1.674442 -2.0733084 .457883 14.523175 .103646 1.208735'.split())
    s=1+k
    if name in ('G1','G2'):
        U,V=(a,a*v) if name=='G1' else (a*v,v)
        x=(1+V*(1+U)/U)/2
        y=(1+V*(1+U))/2
        w=c*(1-V)/2
    else:
        y=(a+int(name[1]))/2
        w=c*min(y,1-y)
        if G:x=y+v/(1-v)
        elif name.endswith('N'):x=y*(1+k*v)
        else:x=s*y+v/(1-v)
    assert x>=y>=w>=0
    if not G:assert y+w<=1
    l=a if name=='G2' else 1-v if name=='G0' or name.endswith('F') else F(1)
    z=[v/s for v in (x,y,w)]
    r=[x if G else max(x/s,y),y,w]
    H=z[:]
    H[int(edge[0])-1]-=u*sum(z)
    H[int(edge[1])-1]-=(1-u)*sum(z)
    assert sum(H)==0
    f=cap
    factor=l**11
    for t,d,m in zip(z,H,r):
        p=t/h
        Q=1716+5544*p+6930*p**2+4200*p**3+1260*p**4+168*p**5+7*p**6
        N=1716*p+4686*p**2+4730*p**3+2154*p**4+2136*p**5/5+283*p**6/10+p**7/7
        factor*=(h+t)**2*h**6*Q
        phi=-K*t*t+b*t**3/3+2*g*(N/Q-p)
        der=-2*K*t+b*t**2+2*g*(1/(h+t)-1/h)
        pi=K-b*t+g/(h+t)**2
        f-=d**2-d*(2*t*d-t*t)+phi+der*(d-t)+2*(m-t)*(t-d)*(pi+d)
    return f*factor

def evaluate(A,d,args):
    # Weighted powers with denominators cleared at once.
    a,b,c,u=args
    M=[[x.numerator**k*x.denominator**(n-1-k) for k in range(n)]
       for x,n in zip(args,(*d,3))]
    result=sum(w*M[0][i]*M[1][j]*M[2][k]*M[3][l] for w,(i,j,k,l)
               in zip(A,product(*map(range,(*d,3)))))
    return F(result,prod(x.denominator**(n-1) for x,n in zip(args,(*d,3))))
def main():
    assert o.admissible([1,-1,1])
    assert not o.admissible([1,-5,5])  # positive endpoints, negative midpoint
    assert not o.admissible([1,-4,4])  # interior zero
    assert not o.admissible([1,0,-1])  # endpoint zero
    assert not o.admissible([0,1,0])   # endpoint zero
    o.majorant()
    count=0
    for name in 'S0N S0F S1N S1F G0 G1 G2'.split():
        for edge,P in o.build(name):
            A,d=o.tables(P)
            scale=None
            for item in ('1/3 1/7 2/5 0','2/3 1/3 4/5 1','1/1001 1000/1001 0 1/7',
                         '30/31 1/101 9/10 1/2','1/5 4/5 0 6/7','1/101 4/7 3/5 99/101'):
                args=list(map(F,item.split()))
                denom=prod((1-x)**(n-1) for x,n in zip(args,d))
                y=[x/(1-x) for x in args[:3]]+[args[3]]
                raw=literal(name,edge,args)
                assert raw>0
                value=evaluate(A,d,y)*denom/raw
                assert value>0
                if scale is None:scale=value
                assert value==scale
                count+=1
            # Verify both local half-interval maps for all three variables.
            for axis in range(3):
                for side in ('left','right'):
                    y=list(map(F,'1/9 4/5 3/4 2/7'.split()))
                    b=y[axis]; z=y[:]
                    z[axis]=b/(2+b) if side=='left' else 1+2*b
                    coeff=(2+b)**(d[axis]-1) if side=='left' else 1
                    assert evaluate(o.transform(A,d,axis,side),d,y)==coeff*evaluate(A,d,z)
            print(name,edge,'passed')
    print(count,'trace comparisons and',count,'subdivision identities passed, with 4 negative controls')
if __name__=='__main__':main()
