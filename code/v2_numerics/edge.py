"""v2 task 2: edge a_e at sigma=0.0075 by parameter swap. At FIXED alpha find the fold in a:
 unknowns (b,a) at fixed |b|=n, secant on da/dn=0 (same scheme as sbr.fold, alpha<->a). F is linear in a (r = H w - a u w_x), so F_a exact.
 a_fold(alpha) is regular through the vertical tangent; a_e = max_alpha a_fold. Continuity guards on M and profile; optional smallest eigenvalue.
usage: edge.py tag N start_npy a_start alpha_list(comma, in order) [eig]"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br, eig0
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,N,snpy,a0=sys.argv[1],int(sys.argv[2]),sys.argv[3],float(sys.argv[4]); ALS=[float(x) for x in sys.argv[5].split(',')]; EIG=len(sys.argv)>6
SG=float(__import__("os").environ.get("SIG","0.0075")); br=Br(N,a0,SG); K=br.K; m=br.m
def F(b,al,a): m.a=a; return br.F(b,al)
def Fa(b,al): f1=F(b,al,1.0); f0=F(b,al,0.0); return f1-f0
def solve(b,al,a,n,tol=1e-10,maxit=30):
    stepn=1.0
    for it in range(maxit):
        m.a=a; Jm=br.J(b,al); fa=Fa(b,al); f=F(b,al,a)
        A=np.zeros((K+1,K+1)); A[:K,:K]=Jm; A[:K,K]=fa; A[K,:K]=b/np.linalg.norm(b)
        lu=sl.lu_factor(A,check_finite=False); m.a=a; m.alpha=al; rr=m.fullres(b)/br.M(b)
        if (rr<tol and abs(np.linalg.norm(b)-n)<1e-12*n) or (it>0 and stepn<1e-13): break
        d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(b)-n],check_finite=False); lam=1.0
        if np.linalg.norm(d[:K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:K])
        if abs(d[K])>0.02: lam=min(lam,0.02/abs(d[K]))
        b=b+lam*d[:K]; a=a+lam*d[K]; stepn=np.linalg.norm(lam*d[:K])/np.linalg.norm(b)
    t=sl.lu_solve(lu,np.r_[np.zeros(K),1.0],check_finite=False)
    return b,a,dict(res=float(rr),its=it,dadn=float(t[K]))
def afold(b,al,a,n):
    b,a,i0=solve(b,al,a,n); n1=n*1.005; b1,a1,i1=solve(b*n1/n,al,a,n1); H=[(n,i0['dadn'],b,a),(n1,i1['dadn'],b1,a1)]
    for it in range(30):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.9),nb*1.1)
        bn,an,inf=solve(bb*nn/np.linalg.norm(bb),al,ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: return bn,an,nn,inf,True
    return bn,an,nn,inf,False
b=rn.resize(np.load(snpy),K); n=float(np.linalg.norm(b)); a=a0; OUT=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"v2_numerics/ed_{tag}.json"); R=[]; bprev=None
for al in ALS:
    t0=time.time(); bn,an,nn,inf,ok=afold(b,al,a,n); M=br.M(bn)
    rel=float(np.linalg.norm(bn-b)/np.linalg.norm(b))
    r=dict(alpha=al,a_fold=float(an),n=float(nn),M=M,res=inf['res'],conv=bool(ok),rel_db_from_prev=rel,sec=round(time.time()-t0))
    if EIG: m.a=an; r['lam0']=str(eig0(br,bn,al))
    R.append(r); log(json.dumps(r)); json.dump(dict(sigma=SG,N=N,pts=R),open(OUT,'w'),indent=1)
    if ok and inf['res']<1e-8 and (not R[:-1] or 0.9<M/R[-2]['M']<1.1): b,a,n=bn,an,nn; np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"v2_numerics/b_ed_{tag}_{al:.4f}.npy"),bn)
    else: log('guard: not accepted as continuation base')
log('done')
