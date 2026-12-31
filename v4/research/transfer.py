"""Outward rational enclosures for the coefficients and the finite-shift transfer."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:raise RuntimeError('Enable assertions')
def root(x,p=43):
    d=10**p
    a=isqrt(x.numerator*d*d//x.denominator)
    l,h=F(a,d),F(a+1,d)
    assert l*l<=x<h*h
    return l,h
def c2(k,C):
    lam=(1+k)**2/(1+2*k)
    return 4/(27*C*lam**2)
S=c2(F('.103646'),F('1.208735'))
G=c2(F('.056841'),F('1.34992'))
def residual(x,y,j):
    u=min(F(1,6),F(11,3)*y*root(x)[j])
    g=root(2*u-3*u*u)[j]-u
    return y*y-S*(1-g)**3
def enclose(left,right,test):
    l,h=F(left),F(right)
    assert test(l,1)<0 and test(h,0)>0
    while h-l>F('1e-24'):
        mid=(l+h)/2
        if test(mid,1)<0:l=mid
        else:
            assert test(mid,0)>0
            h=mid
    return l,h
def report(label,pair):
    a,b=pair
    scale=10**20
    t=a*scale//1
    assert b*scale<t+1
    print(label, 'strictly between',t,'and',t+1,'in units of 1e-20')
for name,x,lower in [('G',G,'.330320853055'),('S',S,'.347004654672')]:
    assert F(lower)**2<x<(F(lower)+F('1e-12'))**2
    report(name,root(x))
report('X=1e-7',enclose('.33','.35',lambda y,j:residual(F('1e-7'),y,j)))
report('crossover',enclose('1e-7','1e-6',lambda x,j:residual(x,root(G)[j],j)))
