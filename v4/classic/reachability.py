"""Rational certificates of the five first-hit paths in the revision.
Run with Python 3.9+ in the same folder as verify.py and limits.py.
No numerical choices depend on floating point.  Each discarded positive
sibling is completed by exhausting its diagonal budget with coats.
"""
from fractions import Fraction as F
from math import prod
from verify import profiles
from limits import configs, lowerlog
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

root = F(5)
ell = F(1,30)
unit = [root]*3

def fraction(P):
    return 1-ell*sum(P)

def check_state(P,H):
    assert sum(H)==0 and 0<fraction(P)<=1
    assert min(a+b for a,b in zip(P,H))>=0

def finish(P,H):
    """Complete an arbitrary diagonal node by deterministic selected coats."""
    P=P[:]
    check_state(P,H)
    for i in range(3):
        amount=P[i]+H[i]
        if not amount:
            continue
        old=fraction(P)
        P[i]-=amount
        new=fraction(P)
        assert new==old+ell*amount and 0<old/new<1
        check_state(P,H)
    assert fraction(P)==1 and all(a+b==0 for a,b in zip(P,H))

def certify(label,index,row):
    h,K,b,g,C=map(F,profiles[label])
    z,d=map(list,zip(*row))
    def pi(y):
        return K-b*y+g/(h+y)**2
    assert h>0 and b>0 and g>0 and root>pi(0)
    targetP=list(map(pi,z))
    targetH=[v-a for v,a in row]
    budgets=[p+m for p,m in zip(targetP,targetH)]
    assert min(z)>0 and min(d)>=0 and min(budgets)>0
    assert sum(targetH)==0 and max(targetP)<root
    assert all(z[i]>=targetH[i] for i in range(3))
    if label=='S':
        last=1
        assert z[0]>max(z[1:]) and sum(z[1:])==1 and d[last]>0
    else:
        last=next(i for i,a in enumerate(d) if a>0)
        p,q,w=(2*t-1 for t in z)
        assert p>=q>0>w and p*q+w*(p+q)==0 and d[last]>0
        # The trace-free diagonal null direction has no zero component.
        null=[1/p,1/q,1/w]
        assert sum(null)==0 and null[last]!=0
    P=unit[:]
    H=[F(0)]*3
    probability=F(1)
    raw=F(1)
    rows=[]
    # The distinguished path has at most two fixed-P transfers.
    for i in range(3):
        for j in range(3):
            t=min(targetH[i]-H[i],H[j]-targetH[j])
            if t<=0:
                continue
            assert i!=j
            old=H[:]
            sibling=old[:]
            a=root+H[i]
            s=a/(a+t)
            assert 0<s<1
            H[i]+=t
            H[j]-=t
            sibling[i]-=a
            sibling[j]+=a
            assert all(s*x+(1-s)*y==v for x,y,v in zip(H,sibling,old))
            n=3-i-j
            assert H[n]==old[n]==sibling[n]
            check_state(P,H)
            finish(P,sibling)
            probability*=s
            raw*=s
            # Throughout each segment, the nonnegative parts are at most
            # those at the target, strictly below z on the chosen coordinate.
            assert all(max(0,H[k])<=z[k] for k in range(3))
            assert max(0,H[last])<z[last]
            rows.append(dict(kind="transfer",normal=n+1,receiver=i+1,donor=j+1,
                             amount=t,probability=s,sibling_H=sibling,H=H[:]))
    assert H==targetH
    assert probability==prod(root/(root+t) for t in H if t>0)
    order=[i for i in range(3) if i!=last]+[last]
    for i in order:
        old=fraction(P)
        P[i]=targetP[i]
        new=fraction(P)
        assert 0<old<new<1
        check_state(P,H)
        raw*=old/new
        rows.append(dict(kind="coat",normal=i+1,size=(new-old)/ell,
                         continuing_raw_share=old/new,P=P[:]))
        for k in range(3):
            assert P[k]>=pi(z[k]) and H[k]<=z[k]
        if i!=last:
            assert P[last]>pi(z[last]) and H[last]<z[last]
    assert P==targetP and raw*fraction(P)==probability*fraction(unit)
    finish(P,H)
    lower=F(0)
    upper=F(0)
    for v,a in row:
        slope=(3-b)*v*v+2*(K-1)*v+2*g*v/(h*(h+v))
        base=v*v*(1-K)-(1-b/3)*v**3-2*g*v/h+a*slope+(1-2*v)*a*a
        s=v/(2*h+v)
        piece=base+2*g*lowerlog(v/h,40)
        lower+=piece
        upper+=piece+4*g*s**81/(81*(1-s*s))
    bound=F('1.25313570741') if label=='S' else F('1.36585157540')
    assert bound<lower<upper<C
    # The sibling and target continuations end with P=-H.
    tag=label+str(index)
    print(tag,"selected %.10f   raw %.10f   score %.14f   minQ %.10g" %
          tuple(map(float,(probability,raw,lower,min(budgets)))))
    return dict(id=tag,z=z,d=d,P=P,H=H,Q=budgets,steps=rows,
                selected_probability=probability,raw_probability=raw,
                score_floor_16=int(lower*10**16),score_ceil_16=-int((-upper*10**16)//1))

if __name__=='__main__':
    paths=[certify(key,i,row) for key in ('S','G') for i,row in enumerate(configs(key),1)]
    with open("paths.json","w") as f:
        json.dump(dict(f="1/2",ell=ell,root=unit,paths=paths),f,default=str,indent=2)
        f.write("\n")
