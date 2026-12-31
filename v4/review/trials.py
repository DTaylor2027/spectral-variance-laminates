"""Check §21 by explicit two-dimensional elimination and completed squares."""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError('Assertions required')
def check(row):
    G=row[0]=='G'
    h,K,b,g,s,x,y,a,c,u,p,r,z,t,tau,lb,ub,floor,pm,pp=map(F,row[1:].split())
    w=F(1,2)-(x-F(1,2))*(y-F(1,2))/(x+y-1) if G else 1-y
    signed=[2*o-1 for o in (x,y,w)]
    if G:assert sum(signed)>0 and sum(signed)**2==sum(o*o for o in signed)
    else:assert y+w==1
    x,y,w,a,c,u=[v/s for v in (x,y,w,a,c,u)]
    assert x>y>w>0 and a>0 and a*c-u*u>0
    A=x-a;B=y-c;C=-A-B;D=-u
    assert C<0 and w-C>0
    def pd(i,j,k):return i>0 and i*j>k*k
    assert pd(1/s-A,1/s-B,D)
    def pi(v):return K-b*v+g/(h+v)**2
    assert pi(0)<5
    off=-g*u*a*c*(1/(h+x)-1/(h+y))**2/((a+c)*(a*c-u*u))
    P1=pi(x)-off*u/a; P2=pi(y)-off*u/c; P3=pi(w)
    assert (P1+P2-2*K+b*(x+y))*u+off*(a+c)==2*g*u/((h+x)*(h+y))
    assert pd(5-P1,5-P2,off) and 5>P3 and pd(P1-pi(1/s),P2-pi(1/s),off)
    q=[P1+A,P2+B,P3+C];v=off+D
    assert pd(q[0],q[1],v) and q[2]>0
    assert D*(P1-P2)+off*(B-A)!=0
    L=s**2/(2*s-1)
    def cost(i,j,k,l):
        i-=L*A;j-=L*B;k-=L*C;l-=L*D
        return q[0]*(i*i+l*l)+q[1]*(j*j+l*l)+q[2]*k*k+2*v*l*(i+j)
    center=[L*(A+v*D/q[0]),L*(B+v*D/q[1]),L*C]
    if G:
        n=[tau**2,1,(1+tau)**2]
        assert sum(n)**2==2*sum(k*k for k in n)
        T=[i-F(1,2) for i in (p,r,z)]
        assert sum(T)>0 and sum(T)**2>sum(i*i for i in T)+2*t*t
    else:
        n=[0,1,1]
        assert pd(r+z-1,p+z-1,t) and p+r>1
    offset=sum(i*(F(1,2)-j) for i,j in zip(n,center))
    assert offset>0
    lower=cost(*center,0)+offset**2/sum(i*i/j for i,j in zip(n,q))
    upper=cost(p,r,z,t)
    gap=(lower-upper)/L
    assert gap>floor
    assert abs(lb-lower)<F(1,2*10**10) and abs(ub-upper)<F(1,2*10**10)
    rad=(A-B)**2+4*D**2; T=10**25
    R=isqrt(rad.numerator*T*T//rad.denominator)
    large=(A+B+F(R,T))/2
    small=(A+B-F(R+1,T))/2
    for mx,mn in ((large,small),(large+F(1,2*T),small+F(1,2*T))):
        assert abs(5/(5+mx)-pp)<F(1,2000000)
        assert abs(25/((5+mx)*(5+max(F(0),mn)))-pm)<F(1,2000000)
    print(row[0],'earlier' if s>1 else 'original','gap in units of 1e-12 (down)',gap*10**12//1)

for row in [
    'S 1.573681 -2.214709 .33333334 13.635028 1 .98 .55 .1 .5 .2 .905870 .154580 .875310 -.152783 0 .1507371001 .1207038643 .0300 .843057 .843785',
    'G .819299 -.9625824 .33333334 3.385377 1 .95 .75 .4 .6 .3 1.583910 1.446427 .079099 .413832 .8284 .7749477222 .6856103280 .0893 .875572 .875572',
    'S 1.674442 -2.0733084 .457883 14.523175 1.103646 .98 .55 .1 .5 .2 .864226 .480091 .525081 -.044859 0 .6304987320 .6241374588 .0063 .855678 .856348',
    'G .835849 -.97500756 .33508076 3.478905 1.056841 .95 .75 .4 .6 .3 1.187251 1.049179 .205713 .116425 .791 .9266355522 .9067000921 .0198 .881471 .881471']:
    check(row)
