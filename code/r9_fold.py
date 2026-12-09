"""r9: p=1 sigma=0.03 fold alpha*, M*, lam_min and alpha_inf (fit of upper branch alpha(M)=alpha_inf - B/M + C/M^2) via bordered Newton (norm constraint), continuation in a.
usage: r9_fold.py tag start_json start_npy a_path(comma) N_list"""
import numpy as np, json, sys, time, scipy.linalg as sl
from scipy.sparse.linalg import eigs, LinearOperator
import r3_newton as rn, r3n3_lin as L
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,sj,sn,apath,Ns=sys.argv[1:6]; apath=[float(x) for x in apath.split(',')]; Ns=[int(x) for x in Ns.split(',')]
class Br:
    def __init__(s,N,a): s.m=L.LinModel(N,4,0.03,nu0=1e-3,alpha=3.5,a=a,crit=10.0,delta=2.0,P=1.0); s.K=s.m.K; s.N=N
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
def Ldx(br,b):
    kk=np.arange(1,br.K+1); xg=np.linspace(0,np.pi,8*br.N+1); wx=float(np.abs(np.cos(np.outer(xg,kk))@(kk*b)).max()); M=br.M(b); return M/wx/(2*np.pi/br.N)
d=json.load(open(sj)); BS=np.load(sn); P=d['points']; i0=int(np.argmin([p['alpha'] for p in P]))
out=dict(rows=[]); OUT=f'audit/r9_{tag}.json'
for N in Ns:
    b=(BS[i0] if BS.ndim==2 else BS).copy(); al=(P[i0]['alpha'] if BS.ndim==2 else d['fold']['alpha_star']); n=float(np.linalg.norm(b))
    for a in apath:
        t0=time.time(); br=Br(N,a); b=rn.resize(b,br.K)
        b,al,n,inf,ok=fold(br,b,al,n); Ms=br.M(b)
        log(f'N={N} a={a} fold alpha*={al:.10f} M*={Ms:.3f} res={inf["res"]:.1e} conv={ok} ({time.time()-t0:.0f}s)')
    lam=eig0(br,b,al); L0=Ldx(br,b); np.save(f'audit/r9_b_{tag}_a{a:g}_N{N}_fold.npy',b)
    # upper branch
    up=[]; bu,au,nu_=b,al,n
    targets=[Ms*k for k in (4,16,64,256,1024) if Ms*k<=4e6]
    for T in targets:
        n_try=nu_*T/br.M(bu)
        for it in range(20):
            bu,au,ii=br.solve(bu*n_try/np.linalg.norm(bu),au,n_try); Mc=br.M(bu)
            if abs(Mc/T-1)<1e-7: break
            n_try*=T/Mc
        nu_=n_try; up.append(dict(M=Mc,alpha=au,res=ii['res'],L_over_dx=Ldx(br,bu)))
    Mu=np.array([u['M'] for u in up]); Au=np.array([u['alpha'] for u in up])
    c2=np.polyfit(1/Mu,Au,2); c1=np.polyfit(1/Mu[-3:],Au[-3:],1)
    rec=dict(a=a,N=N,alpha_star=al,M_star=Ms,n_star=n,res=inf['res'],fold_conv=ok,lam_min=lam.real,lam_min_im=lam.imag,L_over_dx_fold=L0,
             alpha_inf=float(c2[2]),B=float(-c2[1]),C=float(c2[0]),alpha_inf_lin3=float(c1[1]),window=float(c2[2]-al),upper=up)
    log(json.dumps({k:v for k,v in rec.items() if k!='upper'})); out['rows'].append(rec); json.dump(out,open(OUT,'w'),indent=1)
log('done')
