"""Exact regression checks of the matrix reduction on nondiagonal data.
These test algebra, without assuming any given state is an actual first hit.
"""
from fractions import Fraction as F
from itertools import combinations
from verify import profiles,ks

if not __debug__: raise RuntimeError('Enable assertions')
I=range(3)
def diag(v):return [[F(v[i] if i==j else 0) for j in I] for i in I]
def add(*terms):return [[sum(a[i][j] for a in terms) for j in I] for i in I]
def scale(t,a):return [[t*x for x in row] for row in a]
def prod(*terms):
    a=terms[0]
    for b in terms[1:]:
        a=[[sum(a[i][k]*b[k][j] for k in I) for j in I] for i in I]
    return a
def tr(*terms):
    a=prod(*terms)
    return sum(a[i][i] for i in I)
def positive(a):
    assert a==[list(x) for x in zip(*a)]
    assert a[0][0]>0 and a[0][0]*a[1][1]>a[0][1]**2
    assert sum(a[0][i]*(a[1][(i+1)%3]*a[2][(i+2)%3]-a[1][(i+2)%3]*a[2][(i+1)%3]) for i in I)>0

def solve(T,U,g):
    # Solve S T + T S = 2 gamma U T U in symmetric coordinates.
    pairs=[(i,j) for i in I for j in I if i<=j]
    basis=[[[F((min(i,j),max(i,j))==p) for j in I] for i in I] for p in pairs]
    columns=[add(prod(X,T),prod(T,X)) for X in basis]+[scale(2*g,prod(U,T,U))]
    M=[[a[i][j] for a in columns] for i,j in pairs]
    for j in range(6):
        assert M[j][j]!=0
        M[j]=[s/M[j][j] for s in M[j]]
        for i in range(6):
            if i!=j:M[i]=[a-M[i][j]*b for a,b in zip(M[i],M[j])]
    return add(*(scale(row[-1],B) for row,B in zip(M,basis)))

for key,Z0,D0 in [('S',['1.45','.85','.15'],['.12','.08','2.25']),
                   ('G',['1.22','1.22','.14'],['.03','.02','2.53'])]:
    z,d=list(map(F,Z0)),list(map(F,D0))
    assert sum(z)==sum(d)
    h,K,b,g,C=map(F,profiles[key])
    k=ks[key];lam=1+k*k/(1-2*k)
    Z=diag(z);U=diag([1/(h+x) for x in z])
    for j in range(1,10):
        T=diag(d)
        for (a,c),v in zip(combinations(I,2),[1,-2,3]):
            T[a][c]=T[c][a]=F(v*j,10000)
        positive(T)
        H=add(Z,scale(-1,T))
        S=solve(T,U,g)
        Q=add(S,diag([K-b*x for x in z]),H)
        positive(Q)
        assert tr(H)==0 and prod(Q,H)!=prod(H,Q) and prod(Z,H)!=prod(H,Z)
        L=[K+(1-b)*x+g/(h+x)**2 for x in z]
        for i in I:
            assert prod(Q,T)[i][i]==d[i]*(L[i]-d[i])-sum(T[i][l]**2 for l in I if l!=i)
        for sign in [-1,1]:
            t=F(sign,1000)
            u=[0,t,-t] if key=='S' else [t*(x-F(1,2)) for x in z]
            assert all(abs(x)<=k*y for x,y in zip(u,z))
            D=diag(u);R=add(Z,D)
            def frozen(V,a):return 2*tr(V,Q,H)-tr(V,V,Q)/a
            E=diag([x*x+2*x*y-(x+y)**2/lam for x,y in zip(z,u)])
            assert tr(Q,E)>=0
            assert frozen(R,lam)-frozen(Z,1)==-2*tr(D,Q,T)+tr(Q,E)
            # Cancel the separable phi,phi' terms from both expressions.
            lhs=tr(H,H)-tr(H,Z,H)-tr(H,H,Z)+tr(H,Z,Z)+2*tr(D,Q,T)
            rhs=sum((x-y)**2-(x-y)*(2*x*(x-y)-x*x)+2*v*y*(l-y)
                    for x,y,v,l in zip(z,d,u,L))
            rhs+=2*sum((1-z[a]-z[c]-u[a]-u[c])*T[a][c]**2 for a,c in combinations(I,2))
            assert lhs==rhs
    print(key,'18 rational noncommuting checks passed')
