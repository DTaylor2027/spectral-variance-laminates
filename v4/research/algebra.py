"""Exact regression checks of the matrix reduction on nondiagonal data.
These test algebra, without assuming any given state is an actual first hit.
"""
from fractions import Fraction as F
from itertools import combinations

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

