"""Check the two examples for the final dilated stopping rules."""
from oblique import *
from verify import profiles,ratios
cases={'S':['.2','.98','.55','.1','.5'],'G':['.3','.95','.75','.4','.6']}
def setup(m):
    z,T,Z,H,P,Q,*_=case(m,*map(F,cases[m]))
    h,K,b,g,C=map(F,profiles[m])
    k=ratios[m];s=1+k;lam=s*s/(1+2*k)
    z=[x/s for x in z];Z=diag(z); T=scale(1/s,T); H=scale(1/s,H);U=diag([1/(h+x) for x in z])
    S=solve(T,U,g);P=add(S,diag([K-b*x for x in z]));Q=add(P,H)
    pi=lambda x:K-b*x+g/(h+x)**2
    positive(Q);positive(T);block(P,pi(1/s))
    Id=diag([1]*3)
    positive(add(scale(5,Id),scale(-1,P)))
    positive(add(Id,scale(-s,H)))
    assert H[2][2]<0 and P[2][2]==pi(z[2]) and pi(0)<5
    assert all(A[0][2]==A[1][2]==0 for A in [T,P,Q,H])
    assert prod(Q,H)!=prod(H,Q) and prod(Z,H)!=prod(H,Z)
    assert tr(H)==0 and z[0]>z[1]>z[2]>0
    assert add(prod(S,T),prod(T,S))==scale(2*g,prod(U,T,U))
    signed=[2*s*y-1 for y in z]
    assert signed[0]>=signed[1]>0>signed[2]
    if m=='S':assert s*(z[1]+z[2])==1
    else:assert sum(signed)**2==sum(x*x for x in signed)
    return Q,scale(lam,H),lam

trials={'S':['.864226','.480091','.525081','-.044859'],
        'G':['1.187251','1.049179','.205713','.116425']}
def check_final(m):
    Q,H,lam=setup(m)
    x,y,w,j=map(F,trials[m])
    W=[[x,j,0],[j,y,0],[0,0,w]]
    Id=diag([1]*3)
    M=add(W,scale(-F(1,2),Id))
    if m=='S':
        positive(add(scale(tr(M),Id),scale(-1,M)))
        n=[F(0),F(1),F(1)]
    else:
        assert tr(M)>0 and tr(M)**2>tr(M,M)
        t=F('.791');n=[t*t,F(1),(1+t)**2]
        assert sum(n)**2==2*sum(q*q for q in n)
    lo,hi=dual(Q,H,n),cost(Q,H,W)
    assert lo-hi>lam*F('.0063' if m=='S' else '.0198')
    print(m,'diagonal lower %.12f trial %.12f gap after division %.12f'%(float(lo),float(hi),float((lo-hi)/lam)))
    # Bracket the exact two eigenvalues of the 2x2 block of s H_original.
    H0=scale((1+ratios[m])/lam,H)
    a,b,c=H0[0][0],H0[1][1],H0[0][1]
    p=lambda t:(t-a)*(t-b)-c*c
    limits=['.92567','.92568'] if m=='S' else ['.71055','.71056']
    l,r=map(F,limits)
    assert p(l)<0<p(r) and l>max(a,b)
    if m=='G':assert 0<r-a-b<F('.011') and 5*(r-a-b)/l<F('.5')/(1+ratios[m])
    else:assert a+b-r>0
    print('first-hit mass model, physical (rounded for display)')
    h1=(float(a+b)+float((a-b)**2+4*c*c)**.5)/2
    h2=max(0,float(a+b)-h1)
    for s in (1,1+float(ratios[m])):
        pm=5*s/(5*s+h1)
        print('scale %.6f  %.10f  %.10f'%(s,pm*5*s/(5*s+h2),pm))
if __name__=='__main__':
    for m in cases:check_final(m)
