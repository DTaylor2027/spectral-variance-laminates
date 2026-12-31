"""Exact arithmetic for stopping test and bounds on the comparison method."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import prod
if not __debug__:raise RuntimeError('Enable assertions')
def nums(*args):return tuple(map(F,args))
def frac(x):
 return D(x.numerator)/D(x.denominator)
def lowerlog(x,n=48):
 assert x>=0
 t=x/(x+2)
 return 2*sum(t**j/j for j in range(1,2*n,2))
def configs(mode):
 if mode=='S':
  def row(x,t,d):
   x,t,d=nums(x,t,d)
   return [(x,d),(t,1+x-d),(1-t,F(0))]
  return [row('1.4721564785','.14261703','.2360321'),row('.76966517','.60862712','.78291135')]
 x,u,t,a,y=nums('1.22230179','1.69305456','.87220390','.66255124','.73129318')
 h=F(1,2)
 w=h-(u-h)*(t-h)/(u+t-1)
 return [[(x,0),(x,0),(F(3,4)-x/2,F(3,4)+3*x/2)],[(u,a),(t,0),(w,u+t+w-a)],[(y,F(3,8)+3*y/4),(y,F(3,8)+3*y/4),(F(3,4)-y/2,0)]]
def dual(mode):
 rows=configs(mode)
 for row in rows:
  assert min(min(z,d) for z,d in row)>=0 and sum(z-d for z,d in row)==0
  assert any(d==0 for z,d in row)
  z,t,r=[x for x,d in row]
  if mode=='S':assert z>=max(t,r) and t+r==1
  else:
   p,q,w=[2*x-1 for x,d in row]
   assert p>=q>0 and p*q+w*(p+q)==0
 K=[sum(z*(2*d-z) for z,d in row) for row in rows]
 if mode=='S':
  v=K[1]/(K[1]-K[0]);weights=[v,1-v]
 else:
  u=F('.36283020778')
  v=-(K[2]+u*(K[0]-K[2]))/(K[1]-K[2]);weights=[u,v,1-u-v]
 assert min(weights)>0 and sum(weights)==1 and sum(w*k for w,k in zip(weights,K))==0
 data=[(w,z,d) for row,w in zip(rows,weights) for z,d in row]
 B=sum(w*z*z*(z/3-d) for w,z,d in data)
 c=sum(w*(-z**3+z*z+(3*z*z-2*z)*d+(1-2*z)*d*d) for w,z,d in data)
 assert B>0
 target=F('1.25313570738') if mode=='S' else F('1.36585157540')
 assert c+B/3>target
 # Numerator of L' with common positive denominator prod (1+z_i*y)^2
 def mul(a,b):
  r=[F(0)]*(len(a)+len(b)-1)
  for i,x in enumerate(a):
   for j,y in enumerate(b):r[i+j]+=x*y
  return r
 out=[]
 for j,(w,z,d) in enumerate(data):
  t=[w*(z-d),w*z*z]
  for i,(_,q,_) in enumerate(data):
   if i!=j:t=mul(t,[1,2*q,q*q])
  out.append(t)
 coeff=list(map(sum,zip(*out)))
 signs=''.join('+' if a>0 else '-' if a<0 else '0' for a in coeff)
 print(mode,'dual',frac(c+B/3),'B',frac(B),'signs',signs)
 seq=[a>0 for a in coeff if a!=0]
 assert seq[0] and seq[-1] and sum(a!=b for a,b in zip(seq,seq[1:]))==2
 def deriv(y):return sum(w*(z*(1+y*z)-d)/(1+y*z)**2 for w,z,d in data)
 p,q=nums('.6','.8') if mode=='S' else nums('1.1','1.4')
 assert deriv(p)<0<deriv(q)
 for _ in range(60):
  m=(p+q)/2
  if deriv(m)<=0:p=m
  else:q=m
 assert deriv(p)<=0<deriv(q)
 l=sum(w*(lowerlog(z*p,32)-d*q/(1+z*q)) for w,z,d in data)
 print('root bracket',frac(p),frac(q),'L lower',frac(l));assert l>0
 return target
if __name__=='__main__':
 for mode in ('S','G'):dual(mode)

def stop_test():
 h,K,b,g=nums('1.58','-2.216175','0.3358392','13.736015')
 z=nums('.770','.609','.391')
 rho=[1/(h+t) for t in z];r=rho[0]
 D=[K+(1-b)*t+g*(2*r*u-r*r) for t,u in zip(z,rho)]
 m=max(D[1:]);delta=max(abs(u-r) for u in rho)
 def test(a):
  beta=m-2*a+g*delta**2*(sum(z)-a)/a
  return D[0]-a+max(F(0),beta)**2/(4*a)
 for a,cap in [nums('.783','-.000045'),nums('.786','-.00319')]:
  print('test',a,frac(test(a)))
  assert test(a)<cap
 def bounds(z,d,h,K,b,g):
  lo=hi=0
  for v,a in zip(z,d):
   t=v/(2*h+v)
   low=lowerlog(v/h,36)
   up=low+2*t**73/(73*(1-t*t))
   y=-(1-b/3)*v**3-(K-1)*v*v-2*g*v/h
   y+=a*((3-b)*v*v+2*(K-1)*v+2*g*v/(h*(h+v)))+(1-2*v)*a*a
   lo+=y+2*g*low;hi+=y+2*g*up
  return lo,hi
 lo,hi=bounds(z,nums('.786','.984','0'),h,K,b,g)
 print('nominal witness score',frac(lo),frac(hi))
 assert hi<F('1.25313733')
 for pars,coords,target in [
   ((h,K,b,g),nums('.76971885','.60862505','.78291935'),F('1.25314354098')),
   (nums('1.58251603668','-2.224209066415','.33333333334','13.798751779947'),
    nums('.76966517','.60862712','.78291130'),F('1.25313570741'))]:
  h,K,b,g=pars
  x,t,a=coords
  z=[x,t,1-t];d=[a,1+x-a,0]
  Q=[K+(1-b)*v+g/(h+v)**2-j for v,j in zip(z,d)]
  assert min(z)>0 and min(Q)>0 and min(d)>=0 and sum(z)==sum(d) and x>=max(z)
  lo,hi=bounds(z,d,*pars)
  print('feasible local example',frac(lo),frac(hi),'min budget',frac(min(Q)))
  assert lo>target

def constants():
 # Exact square checks. The decimal approximations printed below are descriptive.
 for old,new,method,limit in [('1.253144','1.2531357075','1.25313570738','0.34383419107457'),
                              ('41/30','1.3658515755','1.36585157540','0.32934142448928')]:
  old,new,method,x=nums(old,new,method,limit)
  assert x*x<4/(27*new)<(x+F('1e-14'))**2
  assert 4/(27*method)<(x+F('2e-11'))**2
  print('old, certified, comparison ceiling',*[frac(4/(27*C)).sqrt() for C in (old,new,method)])
 # At X=1e-7, bound the root of the improved implicit inequality.
 # The test (R/c)^(2/3) <= k is equivalent to 27*C*R^2 <= 4*k^3.
 def side(y,C,sharp,low):
  den=10**23
  from math import isqrt
  def root(a,n):
   assert a>=0
   if n==2:return isqrt(a.numerator*den**2//a.denominator)
   l,h=0,den*2
   assert a<8
   while h-l>1:
    mid=(l+h)//2
    if mid**3*a.denominator<=a.numerator*den**3:l=mid
    else:h=mid
   return l
  def enclose(a,n):
   p=root(a,n)
   return F(p,den),F(p+1,den)
  j=int(not low)
  u=F(11,3)*y*enclose(F('1e-7'),2)[j]
  assert 0<u<F(1,6)
  cov=enclose(2*u-3*u*u,2)[j]-u if sharp else enclose(2*u,2)[j]
  return enclose(27*C*y*y/4,3)[j]+cov
 for sharp,s,L,U in [(True,'1.2531357075','.32986722357','.32986722358'),
                      (False,'1.253144','.32967172773','.32967172774')]:
  assert side(F(L),F(s),sharp,False)<1<side(F(U),F(s),sharp,True)
  print('at X=1e-7, root between',L,U)

if __name__=='__main__':
 stop_test()
 constants()
