"""Rational enclosures for the finite-shift consequence of Theorem A."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:raise RuntimeError('Enable assertions')

def root(v):
    d=10**32
    n=isqrt(v.numerator*d*d//v.denominator)
    lo,hi=F(n,d),F(n+1,d)
    assert lo**2<=v<hi**2
    return lo,hi

def c_squared(name,old):
    if old:return 4/(27*F('1.2531357075' if name=='S' else '1.3658515755'))
    k,C=(F('.0185'),F('1.25125')) if name=='S' else (F('.0106'),F('1.36512'))
    return 4/(27*C*(1+k*k/(1-2*k))**2)

def compare(x,y,old):
    # sign of y^2 - c_S^2 (1-g_0(u))^3.
    def bound(j):
        u=min(F(1,6),F(11,3)*y*root(x)[j])
        assert 0<u<F(1,6)
        g=root(2*u-3*u*u)[j]-u
        return y*y-c_squared('S',old)*(1-g)**3
    return bound(0),bound(1)

for old,lo,hi,xlo,xhi in [
        (False,'.32999574986234','.32999574986235','1.19324444298e-7','1.19324444299e-7'),
        (True, '.32986722357633','.32986722357634','1.16685513430e-7','1.16685513431e-7')]:
    assert compare(F('1e-7'),F(lo),old)[1]<0
    assert compare(F('1e-7'),F(hi),old)[0]>0
    g,h=root(c_squared('G',old))
    assert compare(F(xlo),h,old)[1]<0
    assert compare(F(xhi),g,old)[0]>0
    print('Version 3' if old else 'New','at X=1e-7',lo,hi,'crossover',xlo,xhi)
