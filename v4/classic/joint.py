"""Exact certification of the joint stopping laws and the continuation gains.
Requires paths.json from reachability.py, verify.py and limits.py. Uses only
the standard library. Each of the two trees first chooses a target label,
then two binary splits choose its orientation. Coats reach and close each
target. All paths are written in selected-phase probability.
"""
from fractions import Fraction as F
from itertools import product
import json
from verify import profiles
if not __debug__:raise RuntimeError("Enable assertions")
with open("paths.json") as f:
    data=json.load(f)
ell=F(data['ell'])
r=F(5)
half=F(1,2)
def axis(i):
    return [F(i==j) for j in range(3)]
def dot(v,w):
    return sum(a*b for a,b in zip(v,w))
def perm(v,order):
    return [v[i] for i in order]
def check(P,H):
    assert sum(H)==0 and all(a+b>=0 for a,b in zip(P,H))
    p=1-ell*sum(P)
    assert 0<p<=1
    return p
def mix(u,v,s,n,base):
    assert u[n]==v[n] and 0<s<1
    assert [s*a+(1-s)*b for a,b in zip(u,v)]==base
    for w in [u,v,base]:assert check([r]*3,w)==half
def certify(row):
    mode=row['id'][0]
    h,k,b,g,C=map(F,profiles[mode])
    z,d,P,H,Q=[list(map(F,row[name])) for name in ('z','d','P','H','Q')]
    assert all(z[i]==d[i]+H[i] and P[i]==k-b*z[i]+g/(h+z[i])**2
        and Q[i]==P[i]+H[i] for i in range(3))
    assert r>k+g/h**2 and max(P)<r and min(Q)>0
    assert all(H)
    # Put the lone sign last, and the equal signs first.
    a,c,e=next((i,j,3-i-j) for i in range(3) for j in range(i+1,3) if H[i]*H[j]>0)
    assert H[a]*H[e]<0 and H[c]*H[e]<0
    t=-H[e]/(H[c]-H[e])
    assert 1-t==H[c]/(H[c]-H[e]) and t==-H[e]/(H[c]-H[e])
    B=[H[a],-H[a],F(0)]
    mix(B,[-x for x in B],half,2,[0,0,0])
    if H[a]<0:
        # Positive parts along the permutation splits have sum <1/2.
        assert max(H)<half and sum(max(F(0),x) for x in B)<half
    last=1 if mode=='S' else next(i for i in range(3) if d[i]>0)
    assert d[last]>0 and max(H[last],0)<z[last]
    if mode=='S':
        assert z[0]>max(z[1:]) and z[1]+z[2]==1
    else:
        x,y,w=[2*v-1 for v in z]
        assert x>=y>0>w and x*y+w*(x+y)==0
    branches=[]
    for switch in [0,1]:
        swap=[1,0,2] if switch else [0,1,2]
        start=perm(B,swap)
        opts=[perm(o,swap) for o in ([a,c,e],[a,e,c])]
        mix(perm(H,opts[0]),perm(H,opts[1]),1-t,switch,start)
        for o,m in zip(opts,[1-t,t]):
            end=perm(H,o)
            if H[a]>0:
                assert all(max(0,u)<=max(0,v) for u,v in zip(start,end))
            else:
                assert sum(max(x,0) for x in end)<half
            assert all(max(0,x)<=q for x,q in zip(end,perm(z,o)))
            R=[r]*3
            order=[o.index(i) for i in range(3) if i!=last]+[o.index(last)]
            raw=m/2
            coats=[]
            for j in order:
                before=check(R,end)
                size=r-P[o[j]]
                R[j]-=size
                after=check(R,end)
                assert 0<before<after<1
                raw*=before/after
                coats.append(dict(normal=j+1,size=size,continuing_raw_share=before/after))
                assert all(u>=v for u,v in zip(R,perm(P,o)))
                if j!=order[-1]:assert R[order[-1]]==r>P[last]
            assert R==perm(P,o) and raw*check(R,end)==half*m/2
            closure=[]
            for j in range(3):
                before=check(R,end)
                size=R[j]+end[j]
                R[j]-=size
                after=check(R,end)
                assert 0<before<after<=1
                closure.append(dict(normal=j+1,size=size,continuing_raw_share=before/after))
            assert check(R,end)==1 and R==[-v for v in end]
            branches.append(dict(conditioned_on_label=m/2,raw_at_stop_given_label=raw,
                first_H=start,second_normal=switch+1,permutation=[i+1 for i in o],H=end,
                pre_stop_coats=coats,post_stop_coats=closure))
    assert sum(u['conditioned_on_label'] for u in branches)==1
    assert all(sum(u['conditioned_on_label']*u['H'][i] for u in branches)==0 for i in range(3))
    # Choose the new frozen test W. No positivity condition on W is needed.
    label=row["id"]
    x,y=map(F,{'S1':('1.505','-.505'),'S2':('.77','.568'),
               'G1':('1.44','1.44'),'G2':('1.994','1.135'),'G3':('.687','.687')}[label])
    if mode=='S':
        W=[x,y,1-y]
        assert min(W[i]+W[(i+1)%3] for i in range(3))>=1
    else:
        W=[x,y,half-(x-half)*(y-half)/(x+y-1)]
        p,q,w=[2*v-1 for v in W]
        assert p>=q>0>w and q+w>0 and p*q+w*(p+q)==0
    gain=sum(a*(b*b-(c-u)**2) for a,b,c,u in zip(Q,d,W,H))
    floor=F({'S1':'.3929','S2':'.0028','G1':'.0653','G2':'.0697','G3':'.00082'}[label])
    assert gain>floor
    return dict(id=label,branches=branches,W=W,gain=gain,
                cancellation=sum(v*(2*u-v) for v,u in zip(z,d)),
                A=dot(H,H),B=sum((r+v)*v*v for v in H))
def law(mode):
    rec=[certify(d) for d in data['paths'] if d['id'][0]==mode]
    k=[d['cancellation'] for d in rec]
    if mode=='S':
        v=k[1]/(k[1]-k[0]);weights=[v,1-v]
    else:
        u=F('.36283020778')
        v=-(k[2]+u*(k[0]-k[2]))/(k[1]-k[2]);weights=[u,v,1-u-v]
    assert min(weights)>0 and sum(weights)==1 and dot(k,weights)==0
    for d,m in zip(rec,weights):
        d['label_probability']=m
        print(d['id'],'mass %.10f   gain %.10f   W' % (float(m),float(d['gain'])), *map(str,d['W']))
    def average(key):return dot(weights,[d[key] for d in rec])
    L=average('gain')
    print(mode,'average gain %.12f   A %.10f   B %.10f' % tuple(map(float,[L,average('A'),average('B')])))
    assert L>F('.17757' if mode=='S' else '.02819')
    return dict(profile=mode,average_gain=L,A=average('A'),B=average('B'),labels=rec)
if __name__=='__main__':
    out=dict(root_P=[r]*3,root_H=[0]*3,f=half,ell=ell,first_normal=3,laws=list(map(law,'SG')))
    with open('joint.json','w') as f:
        json.dump(out,f,default=str,indent=2)
        f.write('\n')
