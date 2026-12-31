"""Independent replay by point interpolation with integer lower bounds.
Uses Python 3.9+ and NumPy. Does not import the primary verifier.
"""
from fractions import Fraction as R
from math import comb, factorial, prod, lcm
from functools import lru_cache
from itertools import product
import sys, time
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
def settings(s):
 if s:
  return tuple(map(R,['1.573681','-2.214709','.33333334','13.635028','1.25125','1/2']))
 return tuple(map(R,['.819299','-.9625824','.33333334','3.385377','1.36512','5/6']))
def poly_mul(a,b):
 v=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):v[i+j]+=x*y
 return v
# Use a separately normalized integer denominator, with Taylor numerator.
Q=[comb(4,k)*comb(9-k,4) for k in range(5)]
N=poly_mul(Q,[R(0)]+[R((-1)**(i-1),i) for i in range(1,6)])[:6]
def der(p):return [x*k for k,x in enumerate(p)][1:]
def check():
 x=poly_mul(der(N),Q)
 y=poly_mul(der(Q),N)
 z=poly_mul([1,1],[a-b for a,b in zip(x,y)])
 assert z[:-1]==poly_mul(Q,Q) and z[-1]>0 and N[0]==0
 for j in range(5):
  assert sum(Q[k]*comb(k,j)*(-1)**(k-j) for k in range(j,5))>0
def at(p,x):
 y=0
 for k in reversed(p):y=y*x+k
 return y
def functions(s):
 h,K,b,g,C,c=settings(s)
 r=c/(2+c)
 base=2*sum(r**i/i for i in range(1,41,2))+2*r**41/(41*(1-r**2))
 @lru_cache(None)
 def node(z):
  x=(1+z/h)/(1+c)-1
  den=at(Q,x)
  log=base+at(N,x)/den
  phi=-K*z*z+b*z**3/3+2*g*(log-z/h)
  slope=-2*K*z+b*z*z+2*g*(1/(h+z)-1/h)
  return (h+z)**2*den,phi,slope,K-b*z+g/(h+z)**2
 def value(z,l):
  rec=[node(v) for v in z]
  factor=l**9*prod(m[0] for m in rec)
  direction=[0,1,-1] if s else [v-R(1,2) for v in z]
  t=sum(z)
  def corrected(i,j):
   H=list(z)
   H[i]-=t/2; H[j]-=t/2
   raw=sum(y*y-y*(2*w*y-w*w)+phi+slope*(y-w) for y,w,(_,phi,slope,pi) in zip(H,z,rec))
   change=2*sum(u*(w-y)*(pi+y) for u,y,w,(_,phi,slope,pi) in zip(direction,H,z,rec))
   return [factor*(C-raw-beta*change) for beta in [R(-1,20),R(1,20)]]
  v=[corrected(i,i) for i in range(3)]
  out=sum(v,[])
  for i,j in ([(0,1),(0,2)] if s else [(0,1),(0,2),(1,2)]):
   out.extend(2*y-(a+b)/2 for y,a,b in zip(corrected(i,j),v[i],v[j]))
  return out
 return value
def point(key,a,v,c):
 if key=='G1':
  u,V=a,a*v
  return [(1+v*(1+a))/2,(1+V*(1+u))/2,c*(1-V)/2],R(1)
 if key=='G2':
  u,V=a*v,v
  return [(1+(1+u)/a)/2,(1+V*(1+u))/2,c*(1-V)/2],a
 t=(a+int(key[-1]))/2
 r=c*min(t,1-t)
 return [t+v/(1-v)]+([r,t] if key[0]=='R' else [t,r]),1-v
# First prove polynomial degree caps analytically, then invert all grids.
def matrix(n):
 # x_i = i/48 for i=1..n. Expand Lagrange functions after x=y/(1+y).
 d=n-1
 ans=[]
 for i in range(1,n+1):
  q=[1]
  for j in range(1,n+1):
   if j!=i:q=poly_mul(q,[-j,48-j])
  q=[R(v*(-1)**(n-i),factorial(i-1)*factorial(n-i)*comb(d,k)) for k,v in enumerate(q)]
  ans.append(q)
 sc=lcm(*(v.denominator for row in ans for v in row))
 return [[int(v*sc) for v in row] for row in zip(*ans)]
def build(key):
 shape={'G1':(31,22,10),'G2':(19,31,10)}.get(key,(22,10,10))
 axes=[[R(i,48) for i in range(1,d+1)] for d in shape]
 f=functions(key[0]!='G')
 values=[w for abc in product(*axes) for w in f(*point(key,*abc))]
 scale=lcm(*(w.denominator for w in values))
 A=[w.numerator*(scale//w.denominator) for w in values]
 channels=len(A)//prod(shape)
 for n in shape:
  rows=matrix(n);stride=len(A)//n
  result=[]
  for i in range(0,stride,channels):
   data=[A[j::stride] for j in range(i,i+channels)]
   for r in rows:
    result.extend(sum(t*k for t,k in zip(r,row)) for row in data)
  assert len(result)==len(A)
  A=result
 # The largest magnitude is at most 2^61. All averages are downward rounded.
 div=max(0,max(abs(x).bit_length() for x in A)-61)
 return np.array([x>>div for x in A],dtype=np.int64).reshape(shape+(channels//2,2))
def valid(key,box,t):
 if t==0:return True
 k=R('0.0185') if key[0]=='T' else R('0.0106')
 z=[]
 for abc in product(*box):
  if (key=='G2' and abc[0]==0) or (key[0]=='T' and abc[1]==1):return False
  z.append(point(key,*abc)[0])
 # In T1 and G1/G2 coordinates are monotone in each separate variable.
 if key[0]=='T':
  if key=='T0' or abs(t)>box[1][0]:return False
  return all(0<min(v) and abs(t)<=k*min(v[1:]) for v in z)
 return all(x>0 and abs(t*(x-R(1,2)))<=k*x for v in z for x in v)
def choose(key,box):
 yield 0
 if key in ['G0','T0']:return
 # Compute the largest admissible dyadic candidate from the corner values.
 if key=='T1' and box[1][1]==1 or key=='G2' and box[0][0]==0:return
 Z=[point(key,*abc)[0] for abc in product(*box)]
 k=R('0.0185') if key[0]=='T' else R('0.0106')
 if key=='T1':limit=min(box[1][0],k*min(min(z[1:]) for z in Z))
 else:limit=min(k*x/abs(x-R(1,2)) for z in Z for x in z if x!=R(1,2))
 lo=min(1<<19,int(limit*(10<<20)))
 for j in (lo,lo//2,lo//4,lo*3//4,lo//8):
  if j:
   assert valid(key,box,R(j,10*(1<<20)))
   yield j
   yield -j
def positive(A,j):
 a=A[...,0];b=A[...,1]
 if not j:M=a+b
 else:
  # Convex interpolation with denominator 2^20. The two high products
  # sum to at most 2^61 in magnitude and the low sum is below 2^40.
  u=(1<<19)-j;v=(1<<19)+j;mask=(1<<20)-1
  M=(a>>20)*u+(b>>20)*v+(((a&mask)*u+(b&mask)*v)>>20)
 if np.min(M[...,:3])<=0:return False
 for k,(x,y) in enumerate([(0,1),(0,2),(1,2)][:M.shape[-1]-3]):
  p,q,r=M[...,x],M[...,k+3],M[...,y]
  # Only negative middle coefficients require a determinant test.
  # First dispose of those with -q <= min(p,r) strictly on one side.
  need=(q<0)&(-q>=np.minimum(p,r))
  if np.any(need):
   for a,b,c in zip(p[need].tolist(),q[need].tolist(),r[need].tolist()):
    if a*c<=b*b:return False
 return True
def cut(A,axis):
 a=np.moveaxis(A,axis,0)
 l=np.empty_like(a);r=np.empty_like(a)
 for i in range(len(a)):
  l[i]=a[0];r[-1-i]=a[-1]
  if len(a)>1:a=(a[:-1]+a[1:])>>1
 return np.moveaxis(l,0,axis),np.moveaxis(r,0,axis)
def certify(key,A):
 seq=(1,0,2)
 def visit(a,box,depth):
  assert depth<60,(key,box)
  for j in choose(key,box):
   if positive(a,j):return 1
  k=seq[depth%len(seq)]
  left,right=cut(a,k)
  x,y=box[k];m=(x+y)/2
  return visit(left,box[:k]+[(x,m)]+box[k+1:],depth+1)+visit(right,box[:k]+[(m,y)]+box[k+1:],depth+1)
 return visit(A,[(R(0),R(1))]*3,0)
if __name__=='__main__':
 check()
 for key in sys.argv[1:] or ['T0','T1','G0','G1','G2']:
  assert key in ['T0','T1','G0','G1','G2']
  t=time.monotonic()
  a=build(key)
  print(key,'shape',a.shape,'built',round(time.monotonic()-t,1),flush=True)
  print(key,'leaves',certify(key,a),'elapsed',round(time.monotonic()-t,1),flush=True)
