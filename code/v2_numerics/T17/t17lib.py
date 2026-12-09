"""T-17 (Грогби, own code; does NOT use NavSt_neural/kernel). Kernel-modified H in the NavSt gCLM model.
Base model: r3_newton.py + r3n3_lin.py via sigma_stress_p1/sbr.Br (p=1, crit=10, delta=2, nu0=1e-3, PAD=4).
Interpretation I1: H symbol -i sign(k) -> -i sign(k) G(k); applied to both u_x=H w (stretching) and u=d^-1 H w (advection).
G for mode 'ell': exp(-(k l)^2); mode 'm1': homotopy G_s=(1-s)+s*[k==1]  (s=1: only the first mode passes)."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, scipy.linalg as sl, sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br, fold as sbr_fold, eig0
def kernel(k,mode,par):
    if mode=='ell': return np.exp(-(k*par)**2)
    if mode=='m1': return (1-par)+par*(k==1)
    raise ValueError(mode)
def make_br(N,a,sig=0.03):
    br=Br(N,a,sig); br.hm0=br.m.hm.copy(); br.invk0=br.m.invk.copy(); return br
def set_kernel(br,mode,par):
    G=kernel(br.m.k,mode,par); br.m.hm=br.hm0*G; br.m.invk=br.invk0*G; br.G=G
def F(br,b,al,a): br.m.a=a; return br.F(b,al)
def Fa_lin(br,b,al): return F(br,b,al,1.0)-F(br,b,al,0.0)
def solve_a(br,b,al,a,n,tol=1e-10,maxit=30):
    """fixed alpha, unknowns (b,a), |b|=n (copied logic of v2_numerics/edge.py)"""
    K=br.K; m=br.m; stepn=1.0
    for it in range(maxit):
        m.a=a; Jm=br.J(b,al); fa=Fa_lin(br,b,al); f=F(br,b,al,a)
        A=np.zeros((K+1,K+1)); A[:K,:K]=Jm; A[:K,K]=fa; A[K,:K]=b/np.linalg.norm(b)
        lu=sl.lu_factor(A,check_finite=False); m.a=a; m.alpha=al; rr=m.fullres(b)/br.M(b)
        if (rr<tol and abs(np.linalg.norm(b)-n)<1e-12*n) or (it>0 and stepn<1e-13): break
        d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(b)-n],check_finite=False); lam=1.0
        if np.linalg.norm(d[:K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:K])
        if abs(d[K])>0.02: lam=min(lam,0.02/abs(d[K]))
        b=b+lam*d[:K]; a=a+lam*d[K]; stepn=np.linalg.norm(lam*d[:K])/np.linalg.norm(b)
    t=sl.lu_solve(lu,np.r_[np.zeros(K),1.0],check_finite=False)
    return b,a,dict(res=float(rr),its=it,dadn=float(t[K]))
def afold(br,b,al,a,n):
    b,a,i0=solve_a(br,b,al,a,n); n1=n*1.005; b1,a1,i1=solve_a(br,b*n1/n,al,a,n1); H=[(n,i0['dadn'],b,a),(n1,i1['dadn'],b1,a1)]
    for it in range(30):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.9),nb*1.1)
        bn,an,inf=solve_a(br,bb*nn/np.linalg.norm(bb),al,ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: return bn,an,nn,inf,True
    return bn,an,nn,inf,False
def afold_alpha(br,b,al,n,a):
    """fold in alpha at fixed a (sbr.fold)"""
    br.m.a=a; return sbr_fold(br,b,al,n)
def disc(br,b,al,a,eps=1e-4):
    """Lyapunov-Schmidt at fixed a: A=psi.Fbb[v,v], B=psi.(Fba v+Fbb[v,w]), C=psi.(2Fba w+Fbb[w,w]), w=-J^+ F_alpha.
    Also psi.F_alpha/|F_alpha| (zero at the edge) and psi.F_a/|F_a|."""
    m=br.m; m.a=a; J=br.J(b,al); U,S,Vt=np.linalg.svd(J); v=Vt[-1]; psi=U[:,-1]
    Fal=F(br,b,1.0,a)-F(br,b,0.0,a); Faa=F(br,b,al,1.0)-F(br,b,al,0.0)
    if psi@Faa<0: psi=-psi
    e=eps*np.linalg.norm(b); Fb=lambda x:F(br,x,al,a)
    Fbb=lambda u,w:(Fb(b+e*u+e*w)-Fb(b+e*u-e*w)-Fb(b-e*u+e*w)+Fb(b-e*u-e*w))/(4*e*e)
    w=-np.linalg.lstsq(J,Fal-psi*(psi@Fal),rcond=None)[0]; w-=v*(v@w)
    Fbal=lambda u:((F(br,b+e*u,1.0,a)-F(br,b+e*u,0.0,a))-(F(br,b-e*u,1.0,a)-F(br,b-e*u,0.0,a)))/(2*e)
    A=psi@Fbb(v,v); B=psi@(Fbal(v)+Fbb(v,w)); C=psi@(2*Fbal(w)+Fbb(w,w))
    return dict(sig_min=float(S[-1]),sig_ratio=float(S[-1]/S[-2]),psiFal=float(psi@Fal/np.linalg.norm(Fal)),psiFa=float(psi@Faa/np.linalg.norm(Faa)),A=float(A),B=float(B),C=float(C),disc=float(A*C-B*B))
