"""Independent point comparisons for §20. Run in audit/ next to ../research.
The expansion and interpolation programs are the subjects under test.
This finite diagnostic supplements, and cannot replace, their global certificates.
"""
from fractions import Fraction as R
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'research'))
import verify, audit
if not __debug__: raise RuntimeError("Run without -O")
def parameters(g):
    return list(map(R,('0.835849 -0.97500756 0.33508076 3.478905 0.056841 1.34992 5/6' if g else '1.674442 -2.0733084 0.457883 14.523175 0.103646 1.208735 1/2').split()))
def q(x): return 126+x*(280+x*(210+x*(60+5*x)))
def n(x): return x*(126+x*(217+x*(112+x*(R(101,6)+x/5))))
def formula(key,a,v,c,u,i,j):
    g=key[0]=='G'
    h,K,b,gamma,k,C,t=parameters(g)
    s=1+k
    if g and key!='G0':
        if key=='G1':
            m=v*(1+a)
            xi=[(1+m)/2,(1+a*m)/2,c*(1-a*v)/2]
        else:
            xi=[(1+1/a+v)/2,(1+v+a*v*v)/2,c*(1-v)/2]
    else:
        y=(a+int(key[1]))/2
        lo=c*min(y,1-y)
        x=y+v/(1-v) if g else (s*y+v/(1-v) if key[-1]=='F' else y+k*y*v)
        xi=[x,y,lo] if key[0]!='R' else [x,lo,y]
    z=[x/s for x in xi]
    r=xi[:]
    if not g:r[0]=max(z[0],r[1],r[2])
    d=[R(0)]*3
    d[i]=u*sum(z); d[j]=(1-u)*sum(z)
    loss=C
    scale=R(1)
    rho=t/(2+t)
    base=sum(2*rho**e/e for e in range(1,41,2))+2*rho**41/(41*(1-rho**2))
    for x,y,w in zip(z,d,r):
        v0=(x/h-t)/(1+t)
        scale*=(h+x)**2*q(v0)
        F=(1-b/3)*x**3+(K-1)*x*x+2*gamma*(x/h-base-n(v0)/q(v0))
        slope=(3-b)*x*x+2*(K-1)*x+2*gamma*x/(h*(h+x))
        L=K+(1-b)*x+gamma/(h+x)**2
        loss+=F-y*(slope+2*(w-x)*L+(1-2*w)*y)
    assert loss>0
    return scale*loss
def ev(P,values):
    # Evaluate sparse power coefficients by clearing the sampling denominators.
    d=[max((ix>>(8*j))%256 for ix in P) for j in range(3)]
    W=[[x.numerator**k*x.denominator**(D-k) for k in range(D+1)] for x,D in zip(values,d)]
    return R(sum(v*W[0][ix%256]*W[1][(ix>>8)%256]*W[2][ix>>16] for ix,v in P.items()),prod(x.denominator**D for x,D in zip(values,d)))
def mix(values,t):return ((1-t)**2*values[0]+2*t*(1-t)*values[1]+t*t*values[2])/2
points=[('0','0','0'),('1','0','1'),('1','1','1'),('0','1','1'),('2/7','3/11','4/13'),('5/17','12/19','0'),('1/997','996/997','1'),('100/101','1/101','17/31')]
hits=0
for key in 'T0N T1N T0F T1F R0N R1N R0F R1F G0 G1 G2'.split():
    g=key[0]=='G'
    h,K,b,gamma,k,C,t=parameters(g)
    kernels,C1=verify.kernels('G' if g else 'S')
    assert C1==C
    normal=kernels[0][0]/(h*h*q(-t/(1+t)))
    tab=verify.scores(key,kernels,C)
    assess=audit.functions(not g)
    total=0
    for i,j in ([(0,1),(0,2),(1,2)] if g else [(0,1)]):
        powers=verify.coefficients(tab,i,j)
        for point in points:
            a,v,c=map(R,point)
            if (key=='G2' and not a) or (v==1 and (key=='G0' or key.endswith('F'))):continue
            l=a if key=='G2' else (1-v if key.endswith('F') or key=='G0' else R(1))
            den=l*2*(1 if g else k.denominator)
            factor=normal**3*(den*4)**6*(den*2)**3*C.denominator
            A=[ev(P,(a,v,c))/factor for P in powers]
            B=[x/l**9 for x in assess(*audit.point(key,a,v,c),(i,j))]
            for u in map(R,['0','1','1/2','3/17','96/97']):
                raw=formula(key,a,v,c,u,i,j)
                assert raw==mix(A,u)==mix(B,u),(key,point,u,raw,mix(A,u),mix(B,u))
                total+=1
    print(key,total,'exact comparisons',flush=True)
    hits+=total
print('Total',hits,flush=True)
