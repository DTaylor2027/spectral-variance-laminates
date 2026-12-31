"""Numerical solver for the continuation objective (not part of the exact proof).
Supply an exact rank when the input is singular. NumPy is required.
"""
import numpy as np
from itertools import combinations
from numpy.linalg import eigh, norm, solve
I=np.eye(3)
def inner(A,B):return np.sum(A*B)
def cost(Q,H,W):
    return float(np.trace(Q@(W-H)@(W-H)))
def cone(A,kind):
    # Frobenius projection onto the shifted-to-zero cone.
    if kind=='G':
        a=np.trace(A)/np.sqrt(3)
        V=A-np.trace(A)*I/3
        b=norm(V)
        if np.sqrt(2)*a>=b:return A.copy()
        if a+np.sqrt(2)*b<=0:return np.zeros((3,3))
        x=(a+np.sqrt(2)*b)/3
        return x*I/np.sqrt(3)+np.sqrt(2)*x*V/b
    if kind!='S':raise ValueError('expected S or G')
    v,O=eigh(A)
    R=np.ones((3,3))-I
    best=None
    for l in range(4):
        for idx in combinations(range(3),l):
            T=R[list(idx)]
            u=v-T.T@solve(T@T.T,T@v) if l else v
            if min(R@u)<-1e-12*(1+norm(u)):continue
            val=norm(u-v)
            if best is None or val<best[0]:best=val,u
    return (O*best[1])@O.T

def continuation(Q,H,kind,rank=None,tol=1e-11,max_steps=50000):
    """Return value, trial matrix (None when unattained), and diagnostics.
    The error bound describes the exact iteration and ignores roundoff.
    """
    Q,H=map(lambda x:np.asarray(x,dtype=float),(Q,H))
    if kind not in ('G','S'):raise ValueError('expected S or G')
    for X in (Q,H):
        if X.shape!=(3,3) or not np.allclose(X,X.T):raise ValueError('symmetric arrays required')
    q,V=eigh(Q)
    if rank is None:
        if q[0]<=1e-13*max(1,q[-1]):raise ValueError('specify exact rank for nearly singular data')
        rank=3
    if rank not in range(4) or min(q)<-tol or any(abs(q[:3-rank])>tol) or any(q[3-rank:]<=0):
        raise ValueError('rank and spectrum disagree')
    A=H-I/2
    if rank==3:
        alpha=2/(q[0]+q[-1])
        contraction=(q[-1]-q[0])/(q[-1]+q[0])
        U=cone(A,kind)
        for i in range(1,max_steps+1):
            D=U-A
            step=cone(U-alpha*(Q@D+D@Q)/2,kind)
            bound=contraction*norm(step-U)/(1-contraction)
            U=step
            if bound<=tol:
                return cost(Q,H,U+I/2),U+I/2,dict(steps=i,error=bound)
        raise ArithmeticError('iteration limit reached; ill-conditioned input')
    if rank==0:return 0.,I/2,dict(attained=True)
    O=V[:,::-1]
    U=O.T@A@O
    val=0.
    if rank==2:
        M=U[:2,:2]
        t=np.trace(M)
        r=sum(1/q[1:])
        val=max(0.,-t)**2/r
        M+=max(0.,-t)/r*np.diag(1/q[:0:-1])
        if t<=0:
            if norm(U[:2,2])>tol or kind=='G' and norm(M)>tol:
                return float(val),None,dict(attained=False)
            U[:2,2]=0;U[2,:2]=0
            U[2,2]=1+norm(M)
        else:
            U[2,2]=1+norm(M)+(norm(M)**2+2*norm(U[:2,2])**2)/t
    else:
        U[1:,1:]=I[:2,:2]*(2+3*norm(U))
    return float(val),O@U@O.T+I/2,dict(attained=True)
def check():
    Q=np.diag([1.,1.,0.])
    H=np.diag([1.,-1.,0.])
    for kind in ['S','G']:
        for T in [H,H+np.array([[0,0,.25],[0,0,0],[.25,0,0]])]:
            for r in [0,1,2,3]:
                q=np.diag([1.,2.,3.]) if r==3 else np.diag([1.]*r+[0.]*(3-r))
                val,W,info=continuation(q,T,kind,r)
                if r==2:assert val==.5 and ((W is None)==(kind=='G' or T[0,2]!=0))
                if W is not None:
                    assert abs(cost(q,T,W)-val)<1e-10
                    assert norm(cone(W-I/2,kind)-(W-I/2))<1e-10
                    if r==3:
                        D=W-T
                        N=(q@D+D@q)/2
                        assert norm(cone(-N,kind))<1e-9
                        assert abs(inner(W-I/2,N))<1e-9
    print('16 numerical checks passed')
    Q=np.array([[2.,1.,0.],[1.,3.,.5],[0.,.5,1.]])
    for kind in ['S','G']:
        v,W,d=continuation(Q,H,kind)
        print(kind,'noncommuting test',v,d['steps'],'steps',W,sep='\n')
if __name__=='__main__':check()
