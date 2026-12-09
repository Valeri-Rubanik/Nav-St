"""Wrapper for computation 1 (NavSt_neural). Does NOT modify r3_newton.py / r3n3_lin.py / Грогби's files.
Replaces the Hilbert symbol  -i sgn(k)  by  -i sgn(k) g(k),  g=exp(-(k*ell)^2)  (or g=delta_{k,1}: first mode only, 'B sin x' limit),
consistently in H(w) and in u (u_x = H_ell w  =>  u_hat = -g(k) w_hat/|k|).  ell=0 reproduces the original model exactly.
Everything else (viscosity law, sigma smoothing, masks, PAD) is the original code."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, scipy.linalg as sl, sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..','sigma_stress_p1'))
import r3_newton as rn, r3n3_lin as L
from sbr import Br

class KModel(L.LinModel):
    def set_kernel(self, ell=0.0, first=False):
        k=self.k
        if first: g=(k==1).astype(float)
        else: g=np.exp(-(k*ell)**2)
        self.g=g; self.ell=ell; self.first=first
        self.hm=-1j*np.sign(k)*g
        inv=np.zeros_like(k); inv[1:]=1/k[1:]; self.invk=inv*g

    def set_g(self,g):
        k=self.k; self.g=np.asarray(g,float); self.hm=-1j*np.sign(k)*self.g
        inv=np.zeros_like(k); inv[1:]=1/k[1:]; self.invk=inv*self.g

class KBr(Br):
    def __init__(s,N,a,ell=0.0,first=False,sig=0.03):
        s.sig=sig; s.N=N
        s.m=KModel(N,4,sig,nu0=1e-3,alpha=3.5,a=a,crit=10.0,delta=2.0,P=1.0); s.m.set_kernel(ell,first); s.K=s.m.K
    def set_kernel(s,ell,first=False): s.m.set_kernel(ell,first)

def log(x): print(time.strftime('%H:%M:%S'),x,flush=True)

# ---- fold in alpha at fixed a (same scheme as sbr.fold, own copy with guards)
def fold_alpha(br,b,al,n,nit=40):
    b,al,i0=br.solve(b,al,n); n1=n*1.02; b1,al1,i1=br.solve(b.copy()*n1/n,al,n1)
    H=[(n,i0['dadn'],b,al),(n1,i1['dadn'],b1,al1)]; ok=False
    for it in range(nit):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.6),nb*1.6)
        bn,an,inf=br.solve(bb*nn/np.linalg.norm(bb),ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: ok=True; break
    return bn,an,nn,inf,ok

# ---- fold in a at fixed alpha (same scheme as v2_numerics/edge.py)
def F(br,b,al,a): br.m.a=a; return br.F(b,al)
def Fa(br,b,al): return F(br,b,al,1.0)-F(br,b,al,0.0)
def solve_a(br,b,al,a,n,tol=1e-10,maxit=30):
    K=br.K; m=br.m; stepn=1.0
    for it in range(maxit):
        m.a=a; Jm=br.J(b,al); fa=Fa(br,b,al); f=F(br,b,al,a)
        A=np.zeros((K+1,K+1)); A[:K,:K]=Jm; A[:K,K]=fa; A[K,:K]=b/np.linalg.norm(b)
        lu=sl.lu_factor(A,check_finite=False); m.a=a; m.alpha=al; rr=m.fullres(b)/br.M(b)
        if (rr<tol and abs(np.linalg.norm(b)-n)<1e-12*n) or (it>0 and stepn<1e-13): break
        d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(b)-n],check_finite=False); lam=1.0
        if np.linalg.norm(d[:K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:K])
        if abs(d[K])>0.02: lam=min(lam,0.02/abs(d[K]))
        b=b+lam*d[:K]; a=a+lam*d[K]; stepn=np.linalg.norm(lam*d[:K])/np.linalg.norm(b)
    t=sl.lu_solve(lu,np.r_[np.zeros(K),1.0],check_finite=False)
    return b,a,dict(res=float(rr),its=it,dadn=float(t[K]))
def fold_a(br,b,al,a,n):
    b,a,i0=solve_a(br,b,al,a,n); n1=n*1.005; b1,a1,i1=solve_a(br,b*n1/n,al,a,n1); H=[(n,i0['dadn'],b,a),(n1,i1['dadn'],b1,a1)]
    for it in range(30):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.9),nb*1.1)
        bn,an,inf=solve_a(br,bb*nn/np.linalg.norm(bb),al,ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: return bn,an,nn,inf,True
    return bn,an,nn,inf,False

# ---- Karst-Geddes / Dellwo-Keller discriminant AC-B^2 at an a-fold (copy of NavSt_v3/isola/isola_test.py logic)
def disc(br,b,al,a,eps=1e-4):
    m=br.m; m.a=a; J=br.J(b,al); U,S,Vt=np.linalg.svd(J); v=Vt[-1]; psi=U[:,-1]
    Fal=F(br,b,1.0,a)-F(br,b,0.0,a); Fa_=Fa(br,b,al)
    e=eps*np.linalg.norm(b)
    Fb=lambda x: F(br,x,al,a)
    Fbb=lambda u,w:(Fb(b+e*u+e*w)-Fb(b+e*u-e*w)-Fb(b-e*u+e*w)+Fb(b-e*u-e*w))/(4*e*e)
    w=-np.linalg.lstsq(J,Fal-psi*(psi@Fal),rcond=None)[0]; w-=v*(v@w)
    Fbal=lambda u:((F(br,b+e*u,1.0,a)-F(br,b+e*u,0.0,a))-(F(br,b-e*u,1.0,a)-F(br,b-e*u,0.0,a)))/(2*e)
    A=psi@Fbb(v,v); B=psi@(Fbal(v)+Fbb(v,w)); C=psi@(2*Fbal(w)+Fbb(w,w))
    return dict(sig_min=float(S[-1]),sig_ratio=float(S[-1]/S[-2]),psiFal=float(psi@Fal/np.linalg.norm(Fal)),psiFa=float(psi@Fa_/np.linalg.norm(Fa_)),
                A=float(A),B=float(B),C=float(C),disc=float(A*C-B*B))
