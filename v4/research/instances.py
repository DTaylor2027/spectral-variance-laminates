from algebra import *
def case(label,u,x=None,y=None,a=None,c=None):
 G=label=='G'
 if x is None:x,y=(F('.79'),F('.71')) if G else (F('.77'),F('.61'))
 z=[x,y,F(1,2)-(x-F(1,2))*(y-F(1,2))/(x+y-1) if G else 1-y]
 if a is None:a,c=F('.52'),F('.54')
 d=[a,c,sum(z)-a-c]
 h,K,b,g=map(F,('.819299','-.9625824','.33333334','3.385377') if G else ('1.573681','-2.214709','.33333334','13.635028'))
 Z=diag(z); T=diag(d); T[0][1]=T[1][0]=F(u)
 U=diag([1/(h+x) for x in z])
 S=solve(T,U,g)
 H=add(Z,scale(-1,T))
 P=add(S,diag([K-b*x for x in z]))
 Q=add(P,H)
 return z,T,Z,H,P,Q,h,K,b,g
