"""3.2 (Q7): pseudo-arclength arc on FD4 (fd4_fold.FD) at a=1.64 from the FD4 alpha_min fold toward larger n, to see whether the branch turns back in n (n-turn, PS: alpha=0.75373, M=131 at N=1024) i.e. a loop.
Same predictor/corrector/metric as r11 / loop_arc.py, small ds cap (lesson of 3.3).  usage: fd4_arc.py N maxsteps dsmax amax"""
import os as _os
import numpy as np, sys, json, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','p1_independent')); from fd4_fold import FD, log
N,MAXST,DSMAX,AMAX=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])
br=FD(N,p=1.0,a=1.64,sigma=0.03); K=br.K
v=np.load(f'v_amin164_N{N}.npy'); al=[r for r in json.load(open('amin164.json'))['rows'] if r['N']==N][0]['alpha_min_sampled']
def tangent(v,al,tp,sc):
    A=np.zeros((K+1,K+1)); A[:K,:K]=br.J(v,al); A[:K,K]=br.Fa(v); A[K,:K]=tp[:K]/sc; A[K,K]=tp[K]
    z=sl.solve(A,np.r_[np.zeros(K),1.0]); z[:K]/=sc; z/=np.linalg.norm(np.r_[z[:K]*sc,z[K]]); return z
def corr(v,al,vp,ap,t,ds,sc):
    for it in range(12):
        f=br.F(v,al); g=np.dot(t[:K],v-vp)+t[K]*(al-ap)-ds
        A=np.zeros((K+1,K+1)); A[:K,:K]=br.J(v,al); A[:K,K]=br.Fa(v); A[K,:K]=t[:K]; A[K,K]=t[K]
        d=sl.solve(A,-np.r_[f,g]); v=v+d[:K]; al=al+d[K]
        if np.linalg.norm(d[:K])/np.linalg.norm(v)<1e-11 and abs(d[K])<1e-11: break
    return v,al,float(np.abs(br.F(v,al)).max()/br.M(v)**2),it
sc=np.linalg.norm(v); t=tangent(v,al,np.r_[v/np.linalg.norm(v)**2*sc,0.0],sc)
if t[K]*0+np.dot(t[:K],v)<0: t=-t      # direction: increasing n
out=[]; ds=0.002; k=0; prof={}
while k<MAXST and al<AMAX:
    sc=np.linalg.norm(v); v1,a1,rr,it=corr(v+ds*t[:K]*sc,al+ds*t[K],v,al,t,ds,sc)
    if not np.isfinite(a1) or rr>1e-9 or it>=11:
        ds*=0.4
        if ds<1e-6: log('underflow'); break
        continue
    t1=tangent(v1,a1,t,np.linalg.norm(v1))
    if np.dot(t1,t)<0: t1=-t1
    rel=float(np.linalg.norm(v1-v)/np.linalg.norm(v)); v,al,t=v1,a1,t1; k+=1
    rec=dict(k=k,alpha=float(al),M=br.M(v),n=float(np.linalg.norm(v)),ds=ds,rel_dv=rel,ta=float(t[K]),res=rr); out.append(rec); log(json.dumps(rec))
    if k%10==0: prof[f'k{k}']=v.copy()
    ds=min(ds*1.4,DSMAX) if it<=3 else (ds*0.7 if it>=6 else ds)
json.dump(out,open(f'fd4_arc_N{N}.json','w'),indent=1); np.savez_compressed(f'fd4_arc_N{N}_profiles.npz',**prof); log('done')
