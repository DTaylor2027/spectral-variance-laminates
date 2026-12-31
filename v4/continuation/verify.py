"""Exact polynomial certificate. Python 3.9+, standard library only.
Run with assertions enabled. No external files needed.
"""
from fractions import Fraction as F
from math import comb, lcm
from itertools import product
import sys, time
if not __debug__: raise RuntimeError('Enable assertions')
profiles={
 'S':('1.573681','-2.214709','0.33333334','13.635028','1.251250'),
 'G':('0.819299','-0.9625824','0.33333334','3.385377','1.365120')}
ks={'S':F('.0185'),'G':F('.0106')}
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
 z=P({1:1})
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
 # Multiplying by (h+z) again clears L(z)=K+(1-b)z+g/(h+z)^2.
 D,A,B,E=[t*(h+z) for t in (D,A,B,E)]
 unit=z-F(1,2) if profile=='G' else poly(1)
 R=-2*unit*(D*(K+(1-b)*z)+g*sub(Q))
 S=2*unit*D
 polys=[D,A,B,E,R,S]
 scale=lcm(*(F(v).denominator for T in polys for v in T.values()))
 return [[int(F(T.get(i,0))*scale) for i in range(max(T)+1)] for T in polys], C
def chart(name):
 a,v,c=[P({i:1}) for i in axes]
 if name in ('T0','T1'):
  y=a+int(name[1]); w=c*(a if name[1]=='0' else 1-a)
  t,r=(y,w) if name[0]=='T' else (w,y)
  return [(y*(1-v)+2*v,2*(1-v)),(t,poly(2)),(r,poly(2))]
 if name=='G0': return [(a*(1-v)+2*v,2*(1-v)),(a,poly(2)),(c*a,poly(2))]
 if name=='G1': return [(1+v*(1+a),poly(2)),(1+a*v*(1+a),poly(2)),(c*(1-a*v),poly(2))]
 assert name=='G2'
 return [(a+1+a*v,2*a),(1+v*(1+a*v),poly(2)),(c*(1-v),poly(2))]
def scores(name,kernels,C):
 # z_i=p_i/q_i, d_i=u_i*sum z. Homogenize each D at degree m.
 pq=chart(name)
 m=len(kernels[0])-1
 def hom(T,p,q,k):
  assert len(T)<=k+1
  return sum((p**j)*(q**(k-j))*y for j,y in enumerate(T) if y)
 V=[[hom(T,p,q,m+k) for T,k in zip(kernels,[0,3,2,1,2,1])] for p,q in pq]
 # The only nonconstant q_i is q_0, others equal 2.
 l=pq[0][1]; s=2*pq[0][0]+l*(pq[1][0]+pq[2][0])  # sum z=s/(2l)
 base=V[0][0]*V[1][0]*V[2][0]*(2*l)**3*C.numerator
 linear=[];quad=[];dl=[];dq=[]
 for i in range(3):
  fac=V[(i+1)%3][0]*V[(i+2)%3][0]*C.denominator
  r=poly(2) if i==0 else l
  base=base+V[i][1]*fac*r**3
  linear.append(V[i][2]*fac*r**2*s)
  quad.append(V[i][3]*fac*r*s**2)
  m_i=[0,1,-1][i] if name[0]=='T' else 1
  dl.append(m_i*V[i][4]*fac*r**2*s)
  dq.append(m_i*V[i][5]*fac*r*s**2)
 # columns 0,1,2 are vertex values, 3,4,5 edge middle coefficients
 def line(a,b,e):
  return [2*(a+b[i]+e[i]) for i in range(3)]+[2*a+b[i]+b[j] for i,j in ((0,1),(0,2),(1,2))]
 c=line(base,linear,quad);s=line(poly(0),dl,dq)
 if name[0]=='T':c=c[:5];s=s[:5]
 return [100*c_i+u*s_i for c_i,s_i in zip(c,s) for u in (-5,5)]
def tensor(polys):
 deg=[max(i//k%256 for P0 in polys for i in P0) for k in axes]
 shape=[d+1 for d in deg]+[len(polys)]
 A=[P0.get(i+256*j+65536*k,0) for i,j,k in product(*map(range,shape[:3])) for P0 in polys]
 for d in deg:
  sc=lcm(*(comb(d,i) for i in range(d+1)))
  w=len(A)//(d+1)
  L=[[comb(j,i)*(sc//comb(d,i)) for i in range(j+1)] for j in range(d+1)]
  out=[];cols=len(polys)
  for t in range(0,w,cols):
   lines=[A[i::w] for i in range(t,t+cols)]
   for r in L:
    out.extend(sum(x*y for x,y in zip(a,r)) for a in lines)
  A=out
 # Common downward rounding for all coefficients.
 shift=max(0,max(abs(a).bit_length() for a in A)-114)
 return shape,[a>>shift for a in A]
def test(A,cols,t):
 # Interpolate at t using endpoints +/-1/20.
 r=t.denominator-20*t.numerator;s=t.denominator+20*t.numerator
 assert min(r,s)>=0
 for j in range(0,len(A),cols):
  a,b,c,d,e,f,g,h,k,l=A[j:j+10]
  x,y,z=r*a+s*b,r*c+s*d,r*e+s*f
  if min(x,y,z)<=0:return False
  p,q=r*g+s*h,r*k+s*l
  if p<0 and x*y<=p*p or q<0 and x*z<=q*q:return False
  if cols==12:
   u=r*A[j+10]+s*A[j+11]
   if u<0 and y*z<=u*u:return False
 return True
def split(A,shape,axis):
 from math import prod
 n=shape[axis]
 step=prod(shape[axis+1:])
 size=n*step
 L=[0]*len(A);U=[0]*len(A)
 for j in range(0,len(A),size):
  t=A[j:j+size]
  for r in reversed(range(n)):
   ix=j+step*(n-1-r)
   L[ix:ix+step]=t[:step]
   U[j+r*step:j+(r+1)*step]=t[-step:]
   if r:t=[(a+b)>>1 for a,b in zip(t,t[step:])]
 return L,U
def radius(name,box):
 (a,b),(v,w),(c,d)=box
 k=ks['S' if name[0]=='T' else 'G']
 if name in ('G0','T0'):return F(0)
 if name=='T1':
  return min(k*c*(1-b)/2,v)
 if name=='G1':
  zmin=c*(1-b*w)/2
  pos=w*(1+b)
 elif name=='G2':
  zmin=c*(1-w)/2
  if not a:return F(0)
  pos=1/a+w
 else:raise ValueError(name)
 if zmin==0 or not pos:return F(0)
 return min(F(1,20),k*(1+1/pos),k*2*zmin/(1-2*zmin))
def prepare(name):
 prof='S' if name[0]=='T' else 'G'
 return tensor(scores(name,*kernels(prof)))
def prove(name,shape,A,splitter=split):
 seq=[0,1,2]
 counts=[0,0,0];maxdepth=0
 def visit(A,depth,box):
  nonlocal maxdepth
  maxdepth=max(maxdepth,depth)
  if test(A,shape[-1],F(0)):
   counts[0]+=1;return
  m=radius(name,box)
  if m:
   for t in [m,-m,m/2,-m/2,m/4,-m/4,m*3/4,-m*3/4]:
    if test(A,shape[-1],t):
     counts[1 if t>0 else 2]+=1;return
  if depth>63:raise ValueError(('unresolved',name,depth,[tuple(map(float,p)) for p in box],float(m),counts))
  i=seq[depth%len(seq)]
  l,h=box[i];mid=(l+h)/2
  L,U=splitter(A,shape,i)
  for X,p in [(L,(l,mid)),(U,(mid,h))]:
   B=list(box);B[i]=p
   visit(X,depth+1,B)
 visit(A,0,[(F(0),F(1))]*3)
 return counts,maxdepth
if __name__=='__main__':
 for name in sys.argv[1:] or ['T0','T1','G0','G1','G2']:
  t=time.monotonic()
  shape,A=prepare(name)
  print(name,shape,'built',round(time.monotonic()-t,2),flush=True)
  print(name,prove(name,shape,A),'total',round(time.monotonic()-t,2),flush=True)
