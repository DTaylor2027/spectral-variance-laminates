"""Recover the shared index from three scalar observations of actual stop fields.
Run from this directory with the sibling classic directory intact. No dependencies.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from itertools import combinations
from math import prod
if not __debug__:raise RuntimeError("Enable assertions")
def rotation(a,b,c,d):
    s=a*a+b*b+c*c+d*d
    O=[[F(x,s) for x in row] for row in [
      [a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)],
      [2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)],
      [2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d]]]
    for i in range(3):
        for j in range(3): assert sum(x*y for x,y in zip(O[i],O[j]))==(i==j)
    assert sum(O[0][i]*(O[1][(i+1)%3]*O[2][(i+2)%3]-O[1][(i+2)%3]*O[2][(i+1)%3]) for i in range(3))==1
    return O
def law(X):
    p={}
    for label in X['labels']:
        assert sum(F(a['conditioned_on_label']) for a in label['branches'])==1
        for t in label['branches']:
            h=tuple(map(F,t['H']))
            assert sum(h)==0 and any(h)
            w=F(label['label_probability'])*F(t['conditioned_on_label'])
            assert w>0
            p[h]=p.get(h,0)+w
    assert sum(p.values())==1
    assert all(sum(p[h]*h[i] for h in p)==0 for i in range(3))
    assert sum(p[h]*sum(x*x for x in h) for h in p)==F(X['A'])
    return p
def interpolate(values):
    # Coefficients of each Lagrange polynomial in ascending powers.
    result=[]
    for x in values:
        v=[F(1)]
        for y in values:
            if x==y:continue
            v=[(b-y*a)/(x-y) for a,b in zip(v+[0],[0]+v)]
        result.append(v)
    return result
def verify(p,O):
    r=len(p)
    spectra=set(tuple(sorted(h)) for h in p)
    print('atoms',r,'spectra',len(spectra),'initial marginal sizes',[len(set(h[i] for h in p)) for i in range(3)])
    maps=[]
    for row in O:
        y=[sum(x*x*z for x,z in zip(row,h)) for h in p]
        gap=min(abs(u-v) for u,v in combinations(y,2))
        assert gap>0
        print('minimum separation',gap, 'approx',float(gap))
        M=interpolate(y)
        action=[[sum(a*x**j for j,a in enumerate(v)) for x in y] for v in M]
        assert all(action[i][j]==(i==j) for i in range(r) for j in range(r))
        maps.append(action)
    # First site also divides row i by its nonzero probability.
    w=list(p.values())
    for i in range(r):
        for j in range(r):
            for k in range(r):
                assert sum(w[a]*maps[0][i][a]*maps[1][j][a]*maps[2][k][a] for a in range(r))/w[i]==(i==j==k)
    print("All",r**3,"normalized entries verified")
if __name__=='__main__':
    data=json.loads((Path(__file__).resolve().parent.parent/'classic'/'joint.json').read_text())
    O=rotation(2,5,7,8)
    print(O)
    for X in data['laws']:
        print(X['profile'])
        verify(law(X),O)
