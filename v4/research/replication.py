"""Exact finite instances of the rotation-invariant ATG construction."""
from fractions import Fraction as F
from verify import profiles,ratios
if not __debug__:raise RuntimeError('Assertions required')
def example(m):
    assert m>0
    law=[]
    for j in range(1,m+1):
        u=F(j,40*m)
        a,b=(1-u*u)/(1+u*u),2*u/(1+u*u)
        assert (a+b)**2+(a-b)**2==2
        for t in (a-b,a+b):
            assert F('.9')<t<F('1.1')
            for sign in (-1,1):
                x=sign*t/8
                law.append((x,x,-2*x))
    assert len(law)==len(set(law))==4*m
    for k in (3,5,7):
        assert len(set(sum(x**k for x in h) for h in law))==4*m
    A=sum(sum(x*x for x in h) for h in law)/len(law)
    B=sum(sum((5+x)*x*x for x in h) for h in law)/len(law)
    assert A==F(3,32) and B==F(15,32)
    # A permutation of (x,x,-2x) is generated with weights 1/3 and 2/3.
    # Average the first and second coordinates of (x,-2x,x) and (-2x,x,x)
    # with weights 2/3,1/3, then swap the last pair with equal weights.
    for x,_,_ in law:
        p=(x,-2*x,x);q=(-2*x,x,x)
        mid=tuple((2*a+b)/3 for a,b in zip(p,q))
        assert mid==(0,-x,x) and p[2]==q[2]
        assert all(a+b==0 for a,b in zip(mid,(0,x,-x)))
    print('m',m,'atoms',4*m,'A',A,'B',B)
if __name__=='__main__':
    for mode in 'SG':
        h,K,b,g,C=map(F,profiles[mode]);s=1+ratios[mode]
        pi=lambda z:K-b*z+g/(h+z)**2
        assert 5>pi(0) and pi(1/(2*s))>F(11,40) and s*F(11,40)<F(1,2)
    for m in (1,2,3,10,64,200):example(m)
