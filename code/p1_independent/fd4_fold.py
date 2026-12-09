"""3.1: fold alpha* (p=1, sigma=0.03, a=0.5) on the FD4 scheme r3alt_core.Alt (not modified).
Bordered Newton in the odd subspace (w(-x)=-w(x); unknowns w_i, i=1..N/2-1), constraint |v|=n, fold = zero of dalpha/dn (secant), modeled on r9_fold.py / r10_br.py.
Residual F is ALWAYS Alt.F (reference implementation). The Jacobian is built by central finite differences on a batched copy of the same operators
(only difference: |w|_s convolution done by FFT circular convolution of the same truncated kernel, equal to Alt.smooth_abs to ~1e-15; checked at start).
usage: fd4_fold.py tag N_list [p] [alpha_or_None]   (p=2 + alpha -> plain Newton at fixed alpha for the sanity check)"""
import os as _os
import numpy as np, sys, json, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); from r3alt_core import Alt
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
class FD:
    def __init__(s,N,p=1.0,a=0.5,sigma=0.03,alpha=3.5):
        s.m=Alt(N,sigma=sigma,a=a,p=p,alpha=alpha); s.N=N; s.K=N//2-1
        W=s.m.W; ker=np.zeros(N); ker[:W+1]=s.m.g[W:]; ker[N-W:]=s.m.g[:W]; s.kh=np.fft.rfft(ker)   # circular kernel
    def full(s,v):
        w=np.zeros(v.shape[:-1]+(s.N,)); h=s.N//2; w[...,1:h]=v; w[...,h+1:]=-v[...,::-1]; return w
    def F(s,v,al):
        s.m.alpha=al; return s.m.F(s.full(v))[1:s.N//2]
    def Fb(s,V,al):   # batched, rows
        m=s.m; m.alpha=al; w=s.full(V); N=s.N
        wh=np.fft.rfft(w,axis=-1); u=np.fft.irfft(-m.invk*wh,n=N,axis=-1); H=np.fft.irfft(m.hm*wh,n=N,axis=-1)
        aw=np.fft.irfft(np.fft.rfft(np.abs(w),axis=-1)*s.kh,n=N,axis=-1); nu=m.nulaw(aw); h=m.h
        r=lambda f,k: np.roll(f,k,axis=-1)
        nuh=(9*(nu+r(nu,-1))-(r(nu,1)+r(nu,-2)))/16; gh=(27*(r(w,-1)-w)-(r(w,-2)-r(w,1)))/(24*h); Fh=nuh*gh
        diff=(27*(Fh-r(Fh,1))-(r(Fh,-1)-r(Fh,2)))/(24*h); d1=(-r(w,-2)+8*r(w,-1)-8*r(w,1)+r(w,2))/(12*h)
        return (H*w-m.a*u*d1+diff)[...,1:N//2]
    def J(s,v,al,B=128):
        K=s.K; e=1e-6*np.abs(v).max(); Jm=np.empty((K,K))
        for j0 in range(0,K,B):
            j1=min(K,j0+B); E=np.zeros((j1-j0,K)); E[np.arange(j1-j0),np.arange(j0,j1)]=e
            Jm[:,j0:j1]=((s.Fb(v+E,al)-s.Fb(v-E,al))/(2*e)).T
        return Jm
    def Fa(s,v): return s.F(v,1.0)-s.F(v,0.0)
    def M(s,v): return float(np.abs(v).max())
    def solve(s,v,al,n,tol=1e-11,maxit=30):
        stepn=1.0; Jm=None
        for it in range(maxit):
            f=s.F(v,al); rr=np.abs(f).max()/s.M(v)**2
            if Jm is None or it%3==0:
                Jm=s.J(v,al); fa=s.Fa(v); A=np.zeros((s.K+1,s.K+1)); A[:s.K,:s.K]=Jm; A[:s.K,s.K]=fa; A[s.K,:s.K]=v/np.linalg.norm(v); lu=sl.lu_factor(A,check_finite=False)
            if (rr<tol and abs(np.linalg.norm(v)-n)<1e-12*n) or (it>0 and stepn<1e-14): break
            d=sl.lu_solve(lu,-np.r_[f,np.linalg.norm(v)-n],check_finite=False); lam=1.0
            if np.linalg.norm(d[:s.K])>0.2*n: lam=0.2*n/np.linalg.norm(d[:s.K])
            v=v+lam*d[:s.K]; al=al+lam*d[s.K]; stepn=np.linalg.norm(lam*d[:s.K])/np.linalg.norm(v)
        Jm=s.J(v,al); A[:s.K,:s.K]=Jm; A[:s.K,s.K]=s.Fa(v); A[s.K,:s.K]=v/np.linalg.norm(v); lu=sl.lu_factor(A,check_finite=False)
        t=sl.lu_solve(lu,np.r_[np.zeros(s.K),1.0],check_finite=False)
        return v,al,dict(res=float(rr),its=it,dadn=float(t[s.K]))
def fold(br,v,al,n):
    # alpha(n) is extremely flat near the fold (dalpha/dn ~1e-11 is at noise level), so the secant on dalpha/dn wanders (failed_runs/).
    # Robust version: two rounds of sampling alpha(n) on n0*(1+k*h), k=-3..3, quartic/parabola fit, alpha* = fitted minimum; spread of fits = error.
    pts=[]
    for h in (0.03,0.01):
        for k in range(-3,4):
            nn=n*(1+k*h); vv,aa,inf=br.solve(v*nn/np.linalg.norm(v),al,nn); pts.append((nn,aa,inf['res'],inf['dadn'])); log(f'   n={nn:.6f} alpha={aa:.13f} res={inf["res"]:.1e} dadn={inf["dadn"]:.2e}')
            if k==0: v0,a0=vv,aa
        P=np.array(pts[-7:]); c=np.polyfit(P[:,0]-n,P[:,1],2); nmin=n-c[1]/(2*c[0]) if c[0]>0 else n
        n=float(min(max(nmin,n*0.9),n*1.1)); v=v0; al=a0
    vf,af,inf=br.solve(v*n/np.linalg.norm(v),al,n)
    P=np.array(pts); fits={}
    for deg in (2,4):
        for sel,name in ((slice(0,7),'wide'),(slice(7,14),'narrow')):
            Q=P[sel]; cc=np.polyfit(Q[:,0]-n,Q[:,1],deg); xs=np.linspace(Q[:,0].min()-n,Q[:,0].max()-n,20001); fits[f'{name}_deg{deg}']=float(np.polyval(cc,xs).min())
    inf['fits']=fits; inf['alpha_min_sampled']=float(min(P[:,1].min(),af)); ok=bool(c[0]>0)
    return vf,af,n,inf,ok,pts
def fold_secant_unused(br,v,al,n):
    v,al,i0=br.solve(v,al,n); n1=n*1.01; v1,al1,i1=br.solve(v*n1/n,al,n1); H=[(n,i0['dadn'],v,al),(n1,i1['dadn'],v1,al1)]; ok=False
    for it in range(30):
        (na,ga,_,_),(nb,gb,vb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.8),nb*1.25)
        vn,an,inf=br.solve(vb*nn/np.linalg.norm(vb),ab,nn); H.append((nn,inf['dadn'],vn,an)); log(f'   n={nn:.10f} alpha={an:.12f} dadn={inf["dadn"]:.3e} res={inf["res"]:.1e}')
        if abs(nn-nb)<1e-9*nn: ok=True; break
    return vn,an,nn,inf,ok,H
def from_b(b,N):   # pseudospectral sine coefficients -> FD grid values (w=sum b_k sin kx)
    x=-np.pi+2*np.pi/N*np.arange(N); k=np.arange(1,len(b)+1); return (np.sin(np.outer(x,k))@b)[1:N//2]
if __name__=='__main__':
    tag=sys.argv[1]; Ns=[int(x) for x in sys.argv[2].split(',')]; p=float(sys.argv[3]) if len(sys.argv)>3 else 1.0
    falpha=float(sys.argv[4]) if len(sys.argv)>4 else None
    OUT=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/{tag}.json"); out=dict(p=p,rows=[])
    b=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit","r6_b_conv03_s0.03_N4096_fold.npy")) if falpha is None else None
    prev=None
    for N in Ns:
        t0=time.time(); br=FD(N,p=p)
        # check batched operator == Alt.F
        if prev is None: v=from_b(b,N) if b is not None else np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit","r3alt_w_N2048_dt0.02.npy"))[1:N//2]
        else:  # interpolate previous solution (spectrally) to the new grid
            Np=prev[1]; wp=FD(Np,p=p).full(prev[0]); wh=np.fft.rfft(wp); W2=np.zeros(N//2+1,complex); W2[:Np//2]=wh[:Np//2]*N/Np; v=np.fft.irfft(W2,n=N)[1:N//2]
        al0=3.547 if falpha is None else falpha
        chk=float(np.abs(br.Fb(v[None],al0)[0]-br.F(v,al0)).max()/br.M(v)**2)  # relative to M^2 (term scale)
        log(f'N={N} batched-vs-Alt.F rel diff {chk:.1e}; start res {np.abs(br.F(v,al0)).max()/br.M(v)**2:.2e}')
        if falpha is not None:   # plain Newton at fixed alpha (sanity p=2)
            v=v*1.02+0.01*br.M(v)*np.sin(np.arange(1,br.K+1)*np.pi/(br.K+1)*3)   # perturb start to test the Jacobian
            hist=[]
            for it in range(15):
                f=br.F(v,falpha); rr=np.abs(f).max()/br.M(v)**2; hist.append(rr)
                if rr<1e-10 and len(hist)>1 and hist[-1]>0.3*hist[-2]: break
                v=v-np.linalg.solve(br.J(v,falpha),f)
            log('   newton residual history '+' '.join(f'{h:.1e}' for h in hist))
            w=br.full(v); c=float(np.abs(w).max()*falpha/100.0)
            r=dict(N=N,c_grid=c,M=float(np.abs(w).max()),res=float(rr),its=it,chk=chk,sec=time.time()-t0)
        else:
            vf,af,nf,inf,ok,H=fold(br,v,al0,float(np.linalg.norm(v)))
            r=dict(N=N,fits=inf['fits'],alpha_min_sampled=inf['alpha_min_sampled'],alpha_star=float(af),alpha_star_over_crit=float(af)/10,M_star=br.M(vf),n_star=float(nf),res=inf['res'],dadn=inf['dadn'],conv=bool(ok),chk=chk,sec=time.time()-t0)
            Jm=br.J(vf,af); ev=sl.eigvals(Jm); i=np.argmin(np.abs(ev)); r['lam_min']=float(ev[i].real); r['maxRe_other']=float(np.sort(ev.real)[-2]) if N<=4096 else None
            np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/v_{tag}_N{N}.npy"),vf); prev=(vf,N)
        log(json.dumps(r)); out['rows'].append(r); json.dump(out,open(OUT,'w'),indent=1)
    log('done')
