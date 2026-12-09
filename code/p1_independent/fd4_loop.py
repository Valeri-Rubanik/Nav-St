"""3.2: alpha_min (alpha-fold of the isolated loop) at a=1.64, sigma=0.03, p=1 on the FD4 scheme (fd4_fold.FD -> r3alt_core.Alt, unmodified).
Lesson from 3.3: no large jumps. alpha(n) is sampled by SEQUENTIAL continuation in n (step 0.5%) outward from the start in both directions,
each solve starting from the previous converged neighbour; continuity is logged (relative profile change per step).
alpha_min = minimum of quadratic/quartic fits on +-2% and +-5% windows; spread of fits = fit error.
usage: fd4_loop.py tag N_list [span=0.05] [step=0.005]"""
import os as _os
import numpy as np, sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','p1_independent')); from fd4_fold import FD, from_b, log
A=1.64; SIG=0.03
tag=sys.argv[1]; Ns=[int(x) for x in sys.argv[2].split(',')]; SPAN=float(sys.argv[3]) if len(sys.argv)>3 else 0.05; STEP=float(sys.argv[4]) if len(sys.argv)>4 else 0.005
WIN1,WIN2=SPAN/2,SPAN
b=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit","r11_b_r13arc1.64_a1.64_N1024_fold1.npy")); AL0=0.05672
out=dict(a=A,sigma=SIG,rows=[]); prev=None
def interp(vp,Np,N,p=1.0):
    wp=FD(Np,p=p,a=A,sigma=SIG).full(vp); wh=np.fft.rfft(wp); W2=np.zeros(N//2+1,complex); W2[:Np//2]=wh[:Np//2]*N/Np; return np.fft.irfft(W2,n=N)[1:N//2]
for N in Ns:
    t0=time.time(); br=FD(N,p=1.0,a=A,sigma=SIG,alpha=AL0)
    v=from_b(b,N) if prev is None else interp(prev[0],prev[1],N)
    al=AL0 if prev is None else prev[2]
    n0=float(np.linalg.norm(v)); v,al,inf=br.solve(v,al,n0); log(f'N={N} start n={n0:.6f} alpha={al:.12f} M={br.M(v):.5f} res={inf["res"]:.1e} its={inf["its"]}')
    if prev is None or True:
        # recentre: first pass coarse to find min, then fine sampling around it
        pass
    def sweep(v,al,n0,span,step):
        pts={0:(n0,al,br.M(v),inf['res'],0.0)}; V={0:v}; nst=int(round(span/step))
        for sgn in (1,-1):
            vv,aa=v,al
            for k in range(1,nst+1):
                nn=n0*(1+sgn*k*step); w,a2,i2=br.solve(vv*nn/np.linalg.norm(vv),aa,nn)
                rel=float(np.linalg.norm(w-vv)/np.linalg.norm(vv))
                log(f'   k={sgn*k:+d} n={nn:.6f} alpha={a2:.13f} M={br.M(w):.5f} res={i2["res"]:.1e} its={i2["its"]} rel_dv={rel:.2e}')
                if i2['res']>1e-9 or rel>3*step: log('   -> rejected (not converged / jump), stop this side'); break
                pts[sgn*k]=(nn,a2,br.M(w),i2['res'],rel); V[sgn*k]=w; vv,aa=w,a2
        return pts,V
    pts,V=sweep(v,al,n0,0.01,0.002); ks=sorted(pts); kmin=min(ks,key=lambda k:pts[k][1]); log(f'  pass1 min at k={kmin}')
    v=V[kmin]; al=pts[kmin][1]; n0=pts[kmin][0]; inf=dict(res=pts[kmin][3])
    pts,V=sweep(v,al,n0,SPAN,STEP)
    ks=sorted(pts); P=np.array([pts[k] for k in ks]); i=int(np.argmin(P[:,1]))
    if i in (0,len(ks)-1): log('  WARNING: sampled minimum at window edge')
    fits={}
    for win in (WIN1,WIN2):
        for deg in (2,4):
            nc=P[i,0]; sel=np.abs(P[:,0]/nc-1)<=win+1e-9
            if sel.sum()<deg+2: continue
            c=np.polyfit(P[sel,0]-nc,P[sel,1],deg); xs=np.linspace(P[sel,0].min()-nc,P[sel,0].max()-nc,40001); y=np.polyval(c,xs); j=int(np.argmin(y))
            cM=np.polyfit(P[sel,0]-nc,P[sel,2],min(deg,2))
            fits[f'w{win}_d{deg}']=dict(alpha=float(y[j]),n=float(xs[j]+nc),M=float(np.polyval(cM,xs[j])),edge=bool(j in (0,len(xs)-1)))
    am=[f['alpha'] for f in fits.values()]
    r=dict(N=N,alpha_min=float(np.median(am)),fit_spread=float(max(am)-min(am)),alpha_min_sampled=float(P[i,1]),k_min=ks[i],M_min=fits[f'w{WIN1}_d2']['M'],n_min=fits[f'w{WIN1}_d2']['n'],
           fits=fits,max_res=float(P[:,3].max()),max_rel_dv=float(P[:,4].max()),pts=P.tolist(),sec=time.time()-t0)
    log(json.dumps({k:r[k] for k in ('N','alpha_min','fit_spread','alpha_min_sampled','k_min','M_min','max_res','max_rel_dv','sec')}))
    out['rows'].append(r); json.dump(out,open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/{tag}.json"),'w'),indent=1)
    np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/v_{tag}_N{N}.npy"),V[ks[i]]); prev=(V[ks[i]],N,float(P[i,1]))
log('done')
