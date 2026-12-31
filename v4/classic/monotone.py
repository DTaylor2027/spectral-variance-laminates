"""Exact noncommuting and singular examples for Theorem 6."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
if not __debug__:raise RuntimeError('Enable assertions')
def tr(A):return sum(A[i][i] for i in range(3))
def mul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def combine(A,B,s=1,t=-1):
    return [[s*x+t*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**i*x*det([a[:i]+a[i+1:] for a in A[1:]]) for i,x in enumerate(A[0]))
def psd(A):
    assert all(A[i][j]==A[j][i] for i in range(3) for j in range(3))
    return all(det([[A[i][j] for i in ix] for j in ix])>=0 for k in range(1,4)
               for ix in combinations(range(3),k))
V=[[F(1),0,0],[F(3,5),F(4,5),0],[0,0,F(1)]]
def matrix(a):
    return [[sum(q*v[i]*v[j] for q,v in zip(a,V)) for i in range(3)] for j in range(3)]
def run(source,goal):
    a=list(map(F,source))
    b=list(map(F,goal))
    L=[y/x for x,y in zip(a,b)]
    D,E=matrix(a),matrix(b)
    assert psd(D) and psd(E) and tr(D)==tr(E)
    assert mul(D,E)!=mul(E,D)
    assert det(D)==0 if len(a)==2 else det(D)>0
    # On the budget support the nonzero generalized eigenbasis
    # consists of the vectors dual to V.
    for l,v in zip(L,[[F(1),-F(3,4),0],[0,F(5,4),0],[0,0,1]]):
        assert mul(combine(E,D,1,-l),[[x] for x in v])==[[0],[0],[0]]
    pm=F(1)
    for i in range(len(a)):
        for j in range(len(a)):
            t=min(b[i]-a[i],a[j]-b[j])
            if t<=0:continue
            s=a[i]/(a[i]+t)
            S=a[:];S[j]+=a[i];S[i]=0
            old=matrix(a)
            a[i]+=t;a[j]-=t
            plus,minus=matrix(a),matrix(S)
            assert psd(plus) and psd(minus) and 0<s<1
            assert combine(plus,minus,s,1-s)==old
            change=combine(plus,minus)
            assert tr(change)==det(change)==0
            normal={(0,2):[0,1,0],(1,2):[4,-3,0],(0,1):[0,0,1]}[tuple(sorted([i,j]))]
            assert mul(change,[[x] for x in normal])==[[0],[0],[0]]
            pm*=s
    assert a==b and pm==1/prod(l for l in L if l>1)
    pp=1/max(L)
    R=combine(D,E,1/(1-pp),-pp/(1-pp))
    assert psd(R) and tr(R)==tr(D)
    assert combine(E,R,pp,1-pp)==D
    assert (pm,pp)==((F(1,3),F(1,2)) if len(a)==3 else (F(1,2),F(1,2)))
    print('rank',len(a),'model',pm,'physical',pp)
run([1,1,2],[2,F(3,2),F(1,2)])
run([1,1],[2,0])
