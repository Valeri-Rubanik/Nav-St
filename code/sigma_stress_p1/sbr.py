import os as _os
import numpy as np, scipy.linalg as sl, sys
from scipy.sparse.linalg import eigs, LinearOperator
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); import r3_newton as rn, r3n3_lin as L
class Br:
    def __init__(s,N,a,sig=0.03): s.sig=sig; s.m=L.LinModel(N,4,sig,nu0=1e-3,alpha=3.5,a=a,crit=10.0,delta=2.0,P=1.0); s.K=s.m.K; s.N=N
    def F(s,b,al): s.m.alpha=al; return s.m.Fred(b[None])[0]
    def Fa(s,b): return s.F(b,1.0)-s.F(b,0.0)
    def J(s,b,al): s.m.alpha=al; s.m.setbase(s.m.b2oh(b)); return s.m.jac_odd()
    def M(s,b): return float(np.abs(s.m.field(b)).max())
    def solve(s,b,al,n,tol=1e-10,maxit=30):
        stepn=1.0
        for it in range(maxit):
            Jm=s.J(b,al); fa=s.Fa(b); f=s.F(b,al)
            A=np.zeros((s.K+1,s.K+1)); A[:s.K,:s.K]=Jm; A[:s.K,s.K]=fa; A[s.K,:s.K]=b/np.linalg.norm(b)
            lu=sl.lu_factor(A,check_finite=False); s.m.alpha=al; rr=s.m.fullres(b)/s.M(b)
            if (rr<tol and abs(np.linalg.norm(b)-n)<1e-12*n) or (it>0 and stepn<1e-13): break
            d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(b)-n],check_finite=False); lam=1.0
            if np.linalg.norm(d[:s.K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:s.K])
            b=b+lam*d[:s.K]; al=al+lam*d[s.K]; stepn=np.linalg.norm(lam*d[:s.K])/np.linalg.norm(b)
        t=sl.lu_solve(lu,np.r_[np.zeros(s.K),1.0],check_finite=False)
        return b,al,dict(res=float(rr),its=it,dadn=float(t[s.K]))
def fold(br,b,al,n):
    b,al,i0=br.solve(b,al,n); n1=n*1.02; b1,al1,i1=br.solve(b.copy()*n1/n,al,n1); H=[(n,i0['dadn'],b,al),(n1,i1['dadn'],b1,al1)]; ok=False
    for it in range(40):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.6),nb*1.6)
        bn,an,inf=br.solve(bb*nn/np.linalg.norm(bb),ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: ok=True; break
    return bn,an,nn,inf,ok
def eig0(br,b,al):
    Jm=br.J(b,al); lu=sl.lu_factor(Jm,check_finite=False)
    op=LinearOperator(Jm.shape,matvec=lambda v: sl.lu_solve(lu,v,check_finite=False))
    mu=eigs(op,k=3,which='LM',return_eigenvectors=False); lam=1/mu; i=np.argmin(np.abs(lam)); return complex(lam[i])
