"""Test the pathwise interpretation of §14 and weighted stationarity in §20.
Diagonals only. Reproduce with Python 3 and assertions on.
"""
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Assertions required")
def test(profile):
    h,K,b,g,s=map(F,profile.split())
    def pi(z):return K-b*z+g/(h+z)**2
    d=F(1,10);r=1/s
    assert 5>pi(0)>d>pi(r-d)>pi(r)>-F(1,2)
    # Start at (5I,0). Coat axes 1,2 to d for free. The optimizers
    # on these axes remain strictly below r-d. Axis 3 stays at zero.
    P=[d,d,F(5)];H=[F(0)]*3
    def feasible(X):
        assert sum(X)==0 and min(p+x for p,x in zip(P,X))>=0
    prob=F(1)
    for i,v in enumerate([F(5,2),F(1,2)]):
        p=d/(d+v);A=H.copy();B=H.copy()
        A[i]+=v;A[2]-=v;B[i]-=d;B[2]+=d
        feasible(A);feasible(B)
        assert [p*x+(1-p)*y for x,y in zip(A,B)]==H
        assert A[1-i]==B[1-i]==H[1-i]
        # Along either segment, H2 < r-d and H3 <= d. The same
        # bounds hold for their optimizer coordinates. No S hit yet.
        assert max(A[1],B[1])<r-d and max(A[2],B[2])<=d
        H=A;prob*=p
    assert prob==F(1,156) and H==[F(5,2),F(1,2),-3]
    # Complete failures by coats. On the selected path, coat only
    # coordinate 2 to pi(r). Earlier P2>pi(r), so z2<r, z3=0.
    P[1]=pi(r);feasible(H)
    Z=[H[0],r,F(0)]
    assert P[0]>pi(Z[0]) and P[1]==pi(r) and P[2]>pi(0)
    assert s*(Z[1]+Z[2])==1
    cost=(d-P[1])*H[1]**2
    lower=upper=F(0)
    for p,x,z in zip(P,H,Z):
        t=z/(2*h+z)
        assert 0<=t<1
        lo=2*sum(t**j/j for j in range(1,120,2))
        hi=lo+2*t**121/(121*(1-t*t))
        c=p*(2*z*x-z*z)-K*z*z+b*z**3/3-2*g*z/h
        c+=(-2*K*z+b*z*z+2*g*(1/(h+z)-1/h))*(x-z)
        lower+=c+2*g*lo;upper+=c+2*g*hi
    def report(label,x,y):
        scale=10**9; j=x*scale//1
        assert F(j,scale)<x<=y<F(j+1,scale)
        print(label,'between',j,'and',j+1,'in units of 1e-9')
    if s==1:
        assert cost<F('.148') and upper<-F('1.78')
        report('baseline S prefix cost',cost,cost)
        report('baseline S minus Psi',-upper,-lower)
    else:
        M=[2*(p-pi(z))*(z-x) for p,x,z in zip(P,H,Z)]
        D=[max(Z[0],s*Z[1])-Z[0],(s-1)*Z[1],(s-1)*Z[2]]
        assert M[2]>0 and D[1]>0 and all(a*b==0 for a,b in zip(M,D))
        report('earlier S M33',M[2],M[2])
    print('success probability',prob)
test('1.58251603668 -2.224209066415 0.33333333334 13.798751779947 1')
test('1.674442 -2.0733084 0.457883 14.523175 1.103646')
