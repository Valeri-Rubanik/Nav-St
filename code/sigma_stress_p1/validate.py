"""Validation: sbr (sigma-param copy of r10_br) at sigma=0.03, a=0.5 must give alpha*=3.5470 (r6: N=2048 3.5469847291). Also timing of J build+LU at N=4096,8192."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, sys, time, json, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br, fold
out={}
b0=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit","r6_b_conv03_s0.03_N1024_fold.npy"))
for N in (1024,2048):
    t=time.time(); br=Br(N,0.5,0.03); b=rn.resize(b0,br.K)
    bf,af,nf,inf,ok=fold(br,b,3.547,float(np.linalg.norm(b)))
    out[f'N{N}']=dict(alpha_star=af,M=br.M(bf),res=inf['res'],conv=ok,sec=time.time()-t); print(N,out[f'N{N}'],flush=True)
# also via r10_br itself (sigma hardcoded 0.03) to show copy is identical
import r10_br
br=r10_br.Br(2048,0.5); b=rn.resize(b0,br.K); bf,af,nf,inf,ok=r10_br.fold(br,b,3.547,float(np.linalg.norm(b))); out['r10_br_N2048']=af; print('r10_br',af,flush=True)
for N in (4096,8192):
    br=Br(N,0.5,0.015); b=rn.resize(b0,br.K); t=time.time(); J=br.J(b,3.5); t1=time.time(); sl.lu_factor(J); t2=time.time()
    out[f'time_N{N}']=dict(K=br.K,J=t1-t,LU=t2-t1); print(out[f'time_N{N}'],flush=True); del J
json.dump(out,open('validate.json','w'),indent=1)
