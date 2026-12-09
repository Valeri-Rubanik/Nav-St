"""3.3: replicate the r11/r14 pseudo-arclength arc (same tangent/corrector/step control as r11_branch.py) at a=1.7, sigma=0.03 from the alpha_min fold, saving every profile, to locate branch hops.
usage: loop_arc.py N maxsteps dsmax"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
N,MAXST,DSMAX=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); MAXP=int(sys.argv[4]) if len(sys.argv)>4 else MAXST; AMAX=float(sys.argv[5]) if len(sys.argv)>5 else 9.
def tangent(br,b,al,tp,sc):
    J=br.J(b,al); fa=br.Fa(b); K=br.K; A=np.zeros((K+1,K+1)); A[:K,:K]=J; A[:K,K]=fa; A[K,:K]=tp[:K]/sc; A[K,K]=tp[K]
    z=sl.solve(A,np.r_[np.zeros(K),1.0]); z[:K]/=sc; z/=np.linalg.norm(np.r_[z[:K]*sc,z[K]]); return z
def corr(br,b,al,bp,ap,t,ds,sc):
    K=br.K
    for it in range(12):
        J=br.J(b,al); f=br.F(b,al); fa=br.Fa(b); g=np.dot(t[:K]*sc,(b-bp)/sc)+t[K]*(al-ap)-ds
        A=np.zeros((K+1,K+1)); A[:K,:K]=J; A[:K,K]=fa; A[K,:K]=t[:K]; A[K,K]=t[K]
        d=sl.solve(A,-np.r_[f,g]); b=b+d[:K]; al=al+d[K]
        if np.linalg.norm(d[:K])/np.linalg.norm(b)<1e-11 and abs(d[K])<1e-11: break
    br.m.alpha=al; rr=br.m.fullres(b)/br.M(b); return b,al,rr,it
br=Br(N,1.7,0.03); b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit","r11_b_r14arc1.7N2_a1.7_N2048_fold2.npy")),br.K); n=float(np.linalg.norm(b))
b,al,ii=br.solve(b,0.06315,n); log(f'start N={N} alpha={al:.8f} M={br.M(b):.4f}')
out=[]; prof={}
for direction in (-1,1):
    sc=np.linalg.norm(b); K=br.K; t=tangent(br,b,al,np.r_[b/np.linalg.norm(b)**2*sc,0.0],sc)
    if direction<0: t=-t
    bb,aa=b.copy(),al; ds=0.02; k=0
    lim=MAXST if direction<0 else MAXP
    while k<lim and aa<AMAX:
        sc=np.linalg.norm(bb); b1,a1,rr,it=corr(br,bb+ds*t[:K]*sc,aa+ds*t[K],bb,aa,t,ds,sc)
        if not np.isfinite(a1) or rr>1e-8 or it>=11:
            ds*=0.4
            if ds<1e-6: log('underflow'); break
            continue
        t1=tangent(br,b1,a1,t,np.linalg.norm(b1))
        if np.dot(t1,t)<0: t1=-t1
        rel=float(np.linalg.norm(b1-bb)/np.linalg.norm(bb)); 
        bb,aa,t=b1,a1,t1; k+=1; M=br.M(bb)
        rec=dict(dir=direction,k=k,alpha=float(aa),M=M,n=float(np.linalg.norm(bb)),ds=ds,rel_db=rel,ta=float(t[K]),res=float(rr)); out.append(rec); prof[f'd{direction}_k{k}']=bb.copy()
        log(json.dumps(rec))
        ds=min(ds*1.4,DSMAX) if it<=3 else (ds*0.7 if it>=6 else ds)
json.dump(out,open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/loop_arc_N{N}_ds{DSMAX:g}.json"),'w'),indent=1); np.savez_compressed(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"p1_independent/loop_arc_N{N}_ds{DSMAX:g}_profiles.npz"),**prof)
log('done')
