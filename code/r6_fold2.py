"""r6: p=1, a=0.5 fold & upper branch vs sigma. Bordered Newton with norm constraint |b|=n; fold = zero of dalpha/dn (secant).
usage: r6_fold.py tag sigma_list N_list(or 'auto') [ks=1,2,4]"""
import numpy as np, json, sys, time, scipy.linalg as sl, scipy.fft as sf
from scipy.sparse.linalg import eigs, LinearOperator
import r3_newton as rn, r3n3_lin as L
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag=sys.argv[1]; sigs=[float(x) for x in sys.argv[2].split(',')]; Ns=sys.argv[3]; ks=[float(x) for x in (sys.argv[4] if len(sys.argv)>4 else '1,2,4').split(',')]
def Nfor(s):
    n=1024
    while 2*np.pi/n*8>s: n*=2
    return n
OUT=f'audit/r6_{tag}.json'; out=dict(rows=[])
class Br:
    def __init__(s,N,sig): s.m=L.LinModel(N,4,sig,nu0=1e-3,alpha=3.5,a=0.5,crit=10.0,delta=2.0,P=1.0); s.K=s.m.K
    def F(s,b,al): s.m.alpha=al; return s.m.Fred(b[None])[0]
    def Fa(s,b): return s.F(b,1.0)-s.F(b,0.0)
    def J(s,b,al): s.m.alpha=al; s.m.setbase(s.m.b2oh(b)); return s.m.jac_odd()
    def M(s,b): return float(np.abs(s.m.field(b)).max())
    def solve(s,b,al,n,tol=1e-10,maxit=25):
        stepn=1.0
        for it in range(maxit):
            Jm=s.J(b,al); fa=s.Fa(b); f=s.F(b,al)
            A=np.zeros((s.K+1,s.K+1)); A[:s.K,:s.K]=Jm; A[:s.K,s.K]=fa; A[s.K,:s.K]=b/np.linalg.norm(b)
            lu=sl.lu_factor(A,check_finite=False)
            rr=s.m.fullres(b)/s.M(b)
            if (rr<tol and abs(np.linalg.norm(b)-n)<1e-12*n) or (it>0 and stepn<1e-12): break
            d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(b)-n],check_finite=False)
            lam=1.0
            if np.linalg.norm(d[:s.K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:s.K])
            b=b+lam*d[:s.K]; al=al+lam*d[s.K]; stepn=np.linalg.norm(lam*d[:s.K])/np.linalg.norm(b)
        else: rr=s.m.fullres(b)/s.M(b)
        t=sl.lu_solve(lu,np.r_[np.zeros(s.K),1.0],check_finite=False)   # tangent wrt n
        return b,al,dict(res=float(rr),its=it,dadn=float(t[s.K]),J=Jm,lu=lu)
def prof(br,b):
    """|w|_s/crit at y=sigma (from steep zero x=0), max|w_x|, L"""
    m=br.m; N=m.N; oh=m.b2oh(b); irf=lambda X,n=N: sf.irfft(X,n=n)
    big=np.zeros(m.NM//2+1,complex); big[:N//2]=oh[:N//2]; wf=irf(big,m.NM)*m.PAD
    aw=irf(sf.rfft(np.abs(wf))[:N//2+1]/m.PAD*m.Gh)
    kk=np.arange(1,m.K+1); FP=8; xg=np.linspace(0,np.pi,FP*N//2+1)
    wx=max(float(np.abs(np.cos(np.outer(c,kk))@(kk*b)).max()) for c in np.array_split(xg,64))
    x=-np.pi+2*np.pi*np.arange(N)/N; i0=N//2
    yy=np.abs(x[i0:]); aws=np.interp(m.sigma,yy,aw[i0:])/10.0; aw0=aw[i0]/10.0
    M=br.M(b); return dict(M=M,wxmax=wx,L=M/wx,L_over_dx=M/wx/(2*np.pi/N),aw_s_crit=float(aws),aw0_crit=float(aw0),sig_over_dx=m.sigma/(2*np.pi/N))
def eig0(br,b,al):
    Jm=br.J(b,al); lu=sl.lu_factor(Jm,check_finite=False)
    op=LinearOperator(Jm.shape,matvec=lambda v: sl.lu_solve(lu,v,check_finite=False))
    mu=eigs(op,k=3,which='LM',return_eigenvectors=False); lam=1/mu; i=np.argmin(np.abs(lam)); return complex(lam[i])
# start
import os
if os.environ.get('R6START'):
    st=os.environ['R6START']; b=np.load(st); R=[r for r in json.load(open('audit/r6_main_part1.json'))['rows'] if r['kind']=='fold']
    r0=[r for r in R if abs(r['sigma']-float(os.environ['R6SIG0']))<1e-9][0]; al=r0['alpha']; n=r0['n']*float(os.environ.get('R6NSCALE','1'))
else:
    d=json.load(open('audit/r3cl_cont_a0.5_N2048_pad4_M3e6.json')); BS=np.load('audit/r3cl_cont_bs_a0.5_N2048_pad4_M3e6.npy')
    i=int(np.argmin([abs(p['tau']) if p['M']<2000 else 9 for p in d['points']])); b=BS[i]; al=d['points'][i]['alpha']; n=float(np.linalg.norm(b))
log(f'start alpha={al} n={n}')
for s in sigs:
  for N in ([Nfor(s)] if Ns=='auto' else [int(x) for x in Ns.split(',')]):
    t0=time.time(); br=Br(N,s); b=rn.resize(b,br.K)
    # fold: secant on dalpha/dn
    b,al,i0=br.solve(b,al,n); n1=n*1.03; b1,al1,i1=br.solve(b.copy(),al,n1); hist=[(n,i0['dadn']),(n1,i1['dadn'])]
    nn,bb,aa=n1,b1,al1; ok=False
    for it in range(30):
        (na,ga),(nb_,gb)=hist[-2],hist[-1]; nn=nb_-gb*(nb_-na)/(gb-ga)
        nn=min(max(nn,nb_*0.7),nb_*1.4)
        bb,aa,inf=br.solve(bb*nn/np.linalg.norm(bb),aa,nn); hist.append((nn,inf['dadn']))
        if abs(nn-nb_)<1e-9*nn: ok=True; break
    nstar,bstar,astar=nn,bb,aa; P=prof(br,bstar); lam=eig0(br,bstar,astar)
    rec=dict(sigma=s,N=N,kind='fold',k=1.0,alpha=aa,n=nn,res=inf['res'],dadn=inf['dadn'],conv=ok,lam_min=lam.real,lam_min_im=lam.imag,**P)
    log(json.dumps(rec)); out['rows'].append(rec); np.save(f'audit/r6_b_{tag}_s{s:g}_N{N}_fold.npy',bstar)
    Mst=P['M']; bu,au,nu_=bstar,astar,nstar
    for k in ks:
        if k==1.0: continue
        target=k*Mst; hn=[]
        n_try=nu_*(target/br.M(bu))**0.7 if k>1 else nu_
        for it in range(25):
            bu,au,inf=br.solve(bu*n_try/np.linalg.norm(bu),au,n_try); Mc=br.M(bu); hn.append((np.log(n_try),np.log(Mc)))
            if abs(Mc/target-1)<1e-6: break
            if len(hn)>=2: (x0,y0),(x1,y1)=hn[-2],hn[-1]; sl_=(y1-y0)/(x1-x0) if x1!=x0 else 1.0
            else: sl_=1.0
            step=(np.log(target)-np.log(Mc))/max(sl_,0.05); step=max(min(step,0.15),-0.15); n_try=n_try*np.exp(step)
        P=prof(br,bu); rec=dict(sigma=s,N=N,kind='upper',k=k,alpha=au,n=n_try,res=inf['res'],dadn=inf['dadn'],conv=bool(abs(P['M']/target-1)<1e-5 and inf['res']<1e-8),**P)
        log(json.dumps(rec)); out['rows'].append(rec); np.save(f'audit/r6_b_{tag}_s{s:g}_N{N}_k{k:g}.npy',bu)
    json.dump(out,open(OUT,'w'),indent=1); log(f'sigma={s} N={N} done in {time.time()-t0:.0f}s')
    b,al,n=bstar,astar,nstar
log('done')
