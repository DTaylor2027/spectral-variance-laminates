"""Reconstruct the two joint physical trees from raw splits and pure leaves.
Use only the JSON records, with no imports from the certificate programs.
All fields are diagonal and all normals are coordinate axes.
"""
import json
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Enable assertions")
with open("joint.json") as f: data=json.load(f)
with open("paths.json") as f: records={t["id"]:t for t in json.load(f)["paths"]}
ell=F(data["ell"]);f=F(data["f"]);g=1-f
zero=[F(0)]*3
def vadd(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def mul(t,a):return [t*x for x in a]
def sq(a):return sum(x*x for x in a)
def mean(s,a,b):return vadd(mul(s,a),mul(1-s,b))
def split(axis,weight,l,r):
    assert 0<weight<1 and 1<=axis<=3
    return dict(n=axis-1,s=weight,L=l,R=r)
def wrap(node,coats):
    for step in reversed(coats):
        node=split(step['normal'],F(step['continuing_raw_share']),node,dict(chi=0))
    return node
def branch(label,item):
    t=wrap(dict(chi=1),item["post_stop_coats"])
    t.update(mark=label,o=[i-1 for i in item['permutation']],expected=F(item['conditioned_on_label']))
    return wrap(t,item["pre_stop_coats"])
def label_tree(row):
    options=[]
    for pos in [0,2]:
        a,b=row['branches'][pos:pos+2]
        s=2*F(a['conditioned_on_label'])
        assert s+2*F(b['conditioned_on_label'])==1 and a['second_normal']==b['second_normal']
        options.append(split(a['second_normal'],s,branch(row['id'],a),branch(row['id'],b)))
    return split(data['first_normal'],F(1,2),*options)
def labels_tree(rows):
    if len(rows)==1:return label_tree(rows[0])
    s=F(rows[0]['label_probability'])/sum(F(r['label_probability']) for r in rows)
    return split(1,s,label_tree(rows[0]),labels_tree(rows[1:]))
def fraction(t):
    if 'chi' in t:t['p']=F(t['chi'])
    else:t['p']=t['s']*fraction(t['L'])+(1-t['s'])*fraction(t['R'])
    return t['p']
def analyse(t,W,mass):
    # W is the sum of the Haar projections above this node.
    global X,Y,leaves,selected,hits
    p=t['p']
    if 'chi' in t:
        leaves+=1
        selected+=t['chi']
        M=mul(p,sub(W,[g/3]*3))
        X+=mass*sq(M)/f
    else:
        s=t['s'];n=t['n']
        def child(u,weight):
            delta=zero[:]
            delta[n]=u['p']-p
            return analyse(u,vadd(W,delta),weight*mass)
        l=child(t['L'],s)
        r=child(t['R'],1-s)
        M=mean(s,l,r)
        Y+=mass*s*(1-s)*(l[n]-r[n])**2/f
    if 'mark' in t:
        hits+=1
        tag=t['mark']
        ref=records[tag]
        observed=mass*p/f
        assert observed==weights[tag]*t['expected']
        visited[tag]+=observed
        P=mul(1/ell,sub([g/3]*3,W))
        H=mul(1/(ell*p),M)
        for field,val in [('H',H),('P',P),('Q',vadd(P,H))]:
            assert val==[F(ref[field][i]) for i in t['o']]
    return M
for law in data['laws']:
    rows=law['labels']
    tree=labels_tree(rows)
    weights={r['id']:F(r['label_probability']) for r in rows}
    visited=dict.fromkeys(weights,F(0))
    X=Y=F(0)
    leaves=selected=hits=0
    assert fraction(tree)==f and analyse(tree,zero,F(1))==zero
    assert weights==visited and sum(visited.values())==1
    assert X==ell**2*F(law['A']) and Y==ell**3*F(law['B'])
    assert leaves==7*selected and selected==hits==4*len(rows)
    print(law['profile'],'pure leaves',leaves,'selected',selected,
          'hits',hits,'X %.13f  Y %.13f' % (float(X),float(Y)))
