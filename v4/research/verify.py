"""Exact polynomial certificate. Python 3.9+, standard library only.
Run with assertions enabled. No external files needed.
"""
from fractions import Fraction as F
from math import comb, lcm
from itertools import product
import sys, time
if not __debug__: raise RuntimeError('Enable assertions')
profiles={
 'S':('1.674442','-2.0733084','.457883','14.523175','1.208735'),
 'G':('.835849','-.97500756','.33508076','3.478905','1.34992')}
ratios={'S':F('.103646'),'G':F('.056841')}
# Sparse polynomials. The three exponents are base-256 digits.
class P(dict):
 def __add__(A,B):
  C=P(A)
  for i,b in poly(B).items(): C[i]=C.get(i,0)+b
  return P((i,v) for i,v in C.items() if v)
 __radd__=__add__
 def __neg__(A): return P((i,-v) for i,v in A.items())
 def __sub__(A,B): return A+(-B)
 def __rsub__(A,B): return -A+B
 def __mul__(A,B):
  B=poly(B)
  if not A or not B: return P()
  for k in axes: assert max(i//k%256 for i in A)+max(i//k%256 for i in B)<256
  C=P()
  for i,a in A.items():
   for j,b in B.items(): C[i+j]=C.get(i+j,0)+a*b
  return P((i,v) for i,v in C.items() if v)
 __rmul__=__mul__
 def __pow__(A,n):
  assert n>=0
  if n==0: return poly(1)
  if n==1: return A
  H=A**(n//2)
  return H*H if n%2==0 else H*H*A
axes=(1,256,65536)
def poly(v): return v if isinstance(v,P) else P({0:v}) if v else P()
def deriv(A):return P((j-1,j*v) for j,v in A.items() if j)
def majorant(n):
 # Q(0)=1, [n+1/n] Pade approximant to log(1+x).
 X=P({1:1})
 Q=P({j:F(comb(n,j)*comb(2*n+1-j,n),comb(2*n+1,n)) for j in range(n+1)})
 series=P({j:F((-1)**(j+1),j) for j in range(1,n+2)})
 N=P((j,v) for j,v in (Q*series).items() if j<=n+1)
 R=(1+X)*(deriv(N)*Q-N*deriv(Q))-Q*Q
 assert set(R)=={2*n+1} and R[2*n+1]>0 and not N.get(0,0)
 # Check Q(x)>0 on x>=-1 by expanding Q(y-1)
 assert all(v>0 for v in sum((X-1)**j*q for j,q in Q.items()).values())
 assert sum(((-1)**j)*q for j,q in Q.items())>0
 return N,Q
def kernels(profile,n=4):
 h,K,b,g,C=map(F,profiles[profile])
 assert h>0 and b>0 and g>0 and C>0
 N,Q=majorant(n)
 k=ratios[profile];s=1+k
 z=P({1:1/s})
 # log(1+z/h) = log(1+c) + log(1+x).
 c=F(1,2) if profile=='S' else F(5,6)
 x=(z-h*c)* (1/(h*(1+c)))
 def sub(T):return sum(x**j*v for j,v in T.items())
 r=c/(2+c)
 L=2*sum(r**j/j for j in range(1,41,2))+2*r**41/(41*(1-r*r))
 D=(h+z)*sub(Q)
 # D times the three coefficients of -J in increasing deficit degree
 A=D*((1-b/3)*z**3+(K-1)*z**2+2*g*(1/h*z-L))-2*g*(h+z)*sub(N)
 B=-D*((3-b)*z**2+2*(K-1)*z)-2*g/h*z*sub(Q)
 E=D*(2*z-1)
 D,A,B,E=[(h+z)*t for t in (D,A,B,E)]
 B0,E0=B*(1/s),E*(1/s**2)
 B=(B-2*k*z*(D*(K+(1-b)*z)+g*sub(Q)))*(1/s)
 E=(E+2*k*z*D)*(1/s**2)
 polys=[D,A,B,E,B0,E0,-2*(D*(K+(1-b)*z)+g*sub(Q))*(1/s),2*D*(1/s**2)]
 scale=lcm(*(F(v).denominator for T in polys for v in T.values()))
 return [[int(F(T.get(i,0))*scale) for i in range(max(T)+1)] for T in polys], C
def chart(name):
 a,v,c=[P({i:1}) for i in axes]
 if name[:2] in ('T0','R0','T1','R1'):
  y=a+int(name[1]); w=c*(a if name[1]=='0' else 1-a)
  t,r=(y,w) if name[0]=='T' else (w,y)
  assert name[2] in 'NF' and 0<ratios['S']<F(1,8)
  # split above s times the larger lower coordinate
  n=ratios['S'].numerator;l=ratios['S'].denominator
  p,q=(y*(l+n*v),poly(2*l)) if name[2]=='N' else (y*(l+n)*(1-v)+2*l*v,2*l*(1-v))
  return [(p,q),(t,poly(2)),(r,poly(2))]
 if name=='G0': return [(a*(1-v)+2*v,2*(1-v)),(a,poly(2)),(c*a,poly(2))]
 if name=='G1': return [(1+v*(1+a),poly(2)),(1+a*v*(1+a),poly(2)),(c*(1-a*v),poly(2))]
 assert name=='G2'
 return [(a+1+a*v,2*a),(1+v*(1+a*v),poly(2)),(c*(1-v),poly(2))]
def scores(name,kernels,C):
 # xi_i=p_i/q_i, s*d_i=u_i*sum xi. Homogenize each D at degree m.
 pq=chart(name)
 m=len(kernels[0])-1
 def hom(T,p,q,k):
  assert len(T)<=k+1
  return sum((p**j)*(q**(k-j))*y for j,y in enumerate(T) if y)
 V=[[hom(T,p,q,m+k) for T,k in zip(kernels,[0,3,2,1,2,1,1,0])] for p,q in pq]
 if name.endswith('N'):
  change=ratios['S'].denominator*(P({1:1})+int(name[1]))-pq[0][0]
  V[0][2]+=change*V[0][6]
  V[0][3]+=change*V[0][7]
 if name.endswith('F'):V[0][2:4]=V[0][4:6]
 # The only nonconstant q_i is q_0, others equal 2.
 l=pq[0][1]; s=2*pq[0][0]+l*(pq[1][0]+pq[2][0])  # sum xi=s/(2l)
 base=V[0][0]*V[1][0]*V[2][0]*(2*l)**3*C.numerator
 linear=[];quad=[]
 for i in range(3):
  fac=V[(i+1)%3][0]*V[(i+2)%3][0]*C.denominator
  r=poly(2) if i==0 else l
  base=base+V[i][1]*fac*r**3
  linear.append(V[i][2]*fac*r**2*s)
  quad.append(V[i][3]*fac*r*s**2)
 return base,linear,quad
def coefficients(data,i,j):
 base,B,E=data
 # Twice each Bernstein coefficient of u on the edge s*d_i=u*sum xi.
 return [2*(base+B[j]+E[j]),2*base+B[i]+B[j],2*(base+B[i]+E[i])]
def tensor(polys):
 deg=[max(i//k%256 for P0 in polys for i in P0) for k in axes]
 shape=[d+1 for d in deg]
 A=[P0.get(i+256*j+65536*k,0) for i,j,k in product(*map(range,shape)) for P0 in polys]
 for d in deg:
  sc=lcm(*(comb(d,i) for i in range(d+1)))
  # Each iteration converts the leading axis and rotates it to the end.
  w=len(A)//(d+1)
  L=[[comb(j,i)*(sc//comb(d,i)) for i in range(j+1)] for j in range(d+1)]
  out=[]
  for t in range(0,w,3):
   for row in L:
    aa=bb=cc=0
    for q,b in enumerate(row):
     ix=t+q*w
     aa+=b*A[ix]; bb+=b*A[ix+1]; cc+=b*A[ix+2]
    out.extend((aa,bb,cc))
  A=out
 # Keep a lower enclosure for each coefficient, with a common scaling.
 shift=max(0,max(abs(a).bit_length() for a in A)-180)
 return shape,[a>>shift for a in A]
def test(A):
 for i in range(0,len(A),3):
  a,b,c=A[i:i+3]
  if a<=0 or c<=0 or (b<0 and b*b>=a*c):return False
 return True
def split(A,shape,k):
 n=shape[k];w=3
 for m in shape[k+1:]:w*=m
 B=[0]*len(A);C=[0]*len(A)
 for i in range(0,len(A),n*w):
  for j in range(i,i+w):
   row=A[j:j+n*w:w]
   for r in range(n):
    B[j+r*w]=row[0]; C[j+(n-1-r)*w]=row[-1]
    row=[(a+b)>>1 for a,b in zip(row,row[1:])]
 return B,C
def prove(polys,name):
 shape,A=tensor(polys)
 seq=[0,1,2]
 def visit(A,depth,path):
  if test(A):return (1,depth)
  if depth>70:raise ValueError('unresolved '+path)
  L,R=split(A,shape,seq[depth%len(seq)])
  x,d=visit(L,depth+1,path+'0')
  y,e=visit(R,depth+1,path+'1')
  return x+y,max(d,e)
 return shape,visit(A,0,'')
def run(label):
 profile=label[0]
 p,C=kernels(profile)
 charts=[y+x for y in ['T0','T1','R0','R1'] for x in 'NF'] if profile=='S' else ['G0','G1','G2']
 pairs=[(0,1)] if profile=='S' else [(0,1),(0,2),(1,2)]
 for name in charts:
  if len(label)>1 and label[1:]!=name:continue
  data=scores(name,p,C)
  for i,j in pairs:
   start=time.monotonic()
   print(name,i,j,prove(coefficients(data,i,j),name),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
 for name in sys.argv[1:] or ['S','G']:run(name)
