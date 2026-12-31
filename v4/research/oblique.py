"""Rounds 1-3. Rational checks of attainable, noncommuting first hits.
Only standard-library Python and the supplied algebra and instances modules.
"""
from instances import *
if not __debug__:raise RuntimeError('Assertions required')
def cost(Q,H,W):
    U=add(W,scale(-1,H))
    return tr(Q,U,U)
def dual(Q,H,n):
    # Bound a minimization with W diagonal, using a positive multiple of n.
    # The linear coefficient for entry j is -2 (Q H)_jj.
    C=prod(Q,H)
    b=[C[i][i] for i in I];q=[Q[i][i] for i in I]
    r=sum(n[i]*(F(1,2)-b[i]/q[i]) for i in I)/sum(n[i]**2/q[i] for i in I)
    assert r>0
    return tr(Q,H,H)+r*sum(n)-sum((b[i]+r*n[i])**2/q[i] for i in I)
def block(A,c):
    assert A[0][0]>c and (A[0][0]-c)*(A[1][1]-c)>A[0][1]**2
def check(mode,params,test,t):
    z,T,Z,H,P,Q,h,K,b,g=case(mode,*map(F,params))
    pi=lambda x:K-b*x+g/(h+x)**2
    Id=diag([1]*3)
    assert tr(H)==0 and z[0]>z[1]>z[2]>0 and pi(0)<5
    positive(T);positive(Q);positive(add(scale(5,Id),scale(-1,P)))
    positive(add(Id,scale(-1,H)))
    assert all(A[0][2]==A[1][2]==0 for A in [T,P,Q,H])
    assert H[2][2]<0 and P[2][2]==pi(z[2])
    block(P,pi(1))
    U=diag([1/(h+x) for x in z])
    S=add(P,diag([b*x-K for x in z]))
    assert add(prod(S,T),prod(T,S))==scale(2*g,prod(U,T,U))
    assert prod(Q,H)!=prod(H,Q) and prod(Z,H)!=prod(H,Z)
    signed=[2*y-1 for y in z]
    assert signed[0]>=signed[1]>0>signed[2]
    if mode=='S':assert z[1]+z[2]==1
    else:assert sum(signed)**2==sum(x*x for x in signed)
    # Derivative along a planar rotation at the original W=Z.
    C=add(prod(Q,T),prod(T,Q))
    slope=-2*(z[0]-z[1])*C[0][1]
    assert slope!=0
    # Independent check with a rational rotation on the favorable side.
    l=F(1 if slope>0 else -1,10000)
    a,c=(1-l*l)/(1+l*l),2*l/(1+l*l)
    V=[[a,-c,0],[c,a,0],[0,0,F(1)]]
    R=prod(V,Z,list(zip(*V)))
    assert cost(Q,H,R)<cost(Q,H,Z)
    x,y,w,j=map(F,test)
    W=[[x,j,0],[j,y,0],[0,0,w]]
    M=add(W,scale(-F(1,2),Id))
    if mode=='S':
        positive(add(scale(tr(M),Id),scale(-1,M)))
        n=[F(0),F(1),F(1)]
    else:
        assert tr(M)>0 and tr(M)**2>tr(M,M)
        t=F(t)
        n=[t*t,F(1),(1+t)**2]
        assert sum(n)**2==2*sum(q*q for q in n)
    low=dual(Q,H,n)
    high=cost(Q,H,W)
    bound=F('.0300' if mode=='S' else '.0893')
    assert low-high>bound
    print(mode,'slope %.10f  diagonal lower %.12f  general upper %.12f  gain > %s' %
          (float(slope),float(low),float(high),bound))
    return (low,high)
if __name__=='__main__':
    check('S',['.2','.98','.55','.1','.5'],['.905870','.154580','.875310','-.152783'],None)
    check('G',['.3','.95','.75','.4','.6'],['1.58391','1.446427','.079099','.413832'],'.8284')
