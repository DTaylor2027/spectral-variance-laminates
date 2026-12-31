"""Independent replay by point interpolation and unrounded integer subdivision.
Uses Python 3.9+ with no dependencies. Does not import the primary verifier.
"""
from fractions import Fraction as R
from math import comb, factorial, prod, lcm
from functools import lru_cache
from itertools import product
import sys
if not __debug__:raise RuntimeError('Enable assertions')
def settings(s):
 if s:
  return tuple(map(R,['1.674442','-2.0733084','.457883','14.523175','1.208735','1/2','.103646']))
 return tuple(map(R,['.835849','-.97500756','.33508076','3.478905','1.34992','5/6','.056841']))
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
 h,K,b,g,C,c,k=settings(s)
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
 def value(xi,l,pair):
  z=[v/(1+k) for v in xi]
  direction=[k*v for v in z]
  if s:direction[0]=max(z[0],*xi[1:])-z[0]
  rec=[node(v) for v in z]
  factor=l**9*prod(m[0] for m in rec)
  terms=[]
  for u in [R(0),R(1,2),R(1)]:
   H=list(z);t=sum(z)
   H[pair[0]]-=u*t;H[pair[1]]-=(1-u)*t
   # Direct diagonal trace |H|^2 + Psi_Z(-H,H)
   J=sum(y*y-y*(2*w*y-w*w)+phi+slope*(y-w) +2*delta*(w-y)*(pi+y) for y,w,delta,(_,phi,slope,pi) in zip(H,z,direction,rec))
   terms.append((C-J)*factor)
  a,b,c0=terms
  return (2*a,4*b-a-c0,2*c0)
 return value
def point(key,a,v,c):
 if key=='G1':
  u,V=a,a*v
  return [(1+v*(1+a))/2,(1+V*(1+u))/2,c*(1-V)/2],R(1)
 if key=='G2':
  u,V=a*v,v
  return [(1+(1+u)/a)/2,(1+V*(1+u))/2,c*(1-V)/2],a
 t=(a+int(key[1]))/2
 r=c*min(t,1-t)
 if key=='G0':return [t+v/(1-v),t,r],1-v
 k=settings(True)[-1]
 sub=[r,t] if key[0]=='R' else [t,r]
 if key[2]=='N':return [t*(1+k*v)]+sub,R(1)
 return [t*(1+k)+v/(1-v)]+sub,1-v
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
def build(key,pair):
 shape={'G1':(31,22,10),'G2':(19,31,10)}.get(key,(22,10,10))
 axes=[[R(i,48) for i in range(1,d+1)] for d in shape]
 f=functions(key[0]!='G')
 values=[w for abc in product(*axes) for w in f(*point(key,*abc),pair)]
 scale=lcm(*(w.denominator for w in values))
 A=[w.numerator*(scale//w.denominator) for w in values]
 for n in shape:
  rows=matrix(n);stride=len(A)//n
  result=[]
  for i in range(0,stride,3):
   abc=A[i::stride];b1=A[i+1::stride];b2=A[i+2::stride]
   for r in rows:
    u=v=w=0
    for k,t in enumerate(r):
     u+=abc[k]*t; v+=b1[k]*t;w+=b2[k]*t
    result.extend((u,v,w))
  assert len(result)==len(A)
  A=result
 # Remove the exact common multiplier before subdivision.
 from math import gcd
 g=gcd(*A)
 return shape, [x//g for x in A]
def positive(A):
 for j in range(0,len(A),3):
  p,q,r=A[j],A[j+1],A[j+2]
  if min(p,r)<=0:return False
  if q<0 and p*r<=q*q:return False
 return True
def certify(shape,A,depth=0):
 if positive(A):return 1
 assert depth<100
 axis=(1,0,2)[depth%3]
 lines=shape[axis]
 step=3*prod(shape[axis+1:])
 bsize=step*lines
 L=[0]*len(A);U=[0]*len(A)
 for j in range(0,len(A),bsize):
  t=A[j:j+bsize]
  # All midpoints share an omitted positive factor 2**(lines-1).
  for r in reversed(range(lines)):
   offset=j+step*(lines-1-r)
   L[offset:offset+step]=[x<<r for x in t[:step]]
   U[j+r*step:j+(r+1)*step]=[x<<r for x in t[-step:]]
   if r:t=[x+y for x,y in zip(t,t[step:])]
 return certify(shape,L,depth+1)+certify(shape,U,depth+1)
def main():
 check()
 for key in (sys.argv[1:] or ['T0N','T0F','T1N','T1F','R0N','R0F','R1N','R1F','G0','G1','G2']):
  assert key in ['T0N','T0F','T1N','T1F','R0N','R0F','R1N','R1F','G0','G1','G2']
  for pair in ([(0,1),(0,2),(1,2)] if key.startswith('G') else [(0,1)]):
   print(key,pair,certify(*build(key,pair)),flush=True)
if __name__=='__main__':main()
