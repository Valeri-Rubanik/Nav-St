"""3.3: at fixed n (M~74.4) on N=2048 and N=4096 the physical loop has three distinct solutions; this is what the r14 N=2048 arc jumped across (alpha 0.065 -> 0.240)."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
out=[]
for N in (2048,4096):
    J=[r for r in json.load(open(f'loop_arc_N{N}_ds0.005.json')) if r['dir']<0]; P=np.load(f'loop_arc_N{N}_ds0.005_profiles.npz')
    n=84.6634; br=Br(N,1.7,0.03); sols=[]
    # pick arc points closest in n on each monotone piece: alpha<0.08, 0.1<alpha<0.17, 0.2<alpha<0.27
    for lo,hi in ((0.0,0.08),(0.1,0.17),(0.2,0.27)):
        c=[r for r in J if lo<r['alpha']<hi]; r=min(c,key=lambda r:abs(r['n']-n))
        b=rn.resize(P[f"d-1_k{r['k']}"],br.K); b,al,ii=br.solve(b,r['alpha'],n); br.m.alpha=al
        sols.append(b); rec=dict(N=N,alpha=float(al),M=br.M(b),n=float(np.linalg.norm(b)),res=float(br.m.fullres(b)/br.M(b)),start_k=r['k']); out.append(rec); print(rec,flush=True)
    for i in range(3):
        for j in range(i+1,3): print(f'  N={N} rel|b{i}-b{j}|={np.linalg.norm(sols[i]-sols[j])/np.linalg.norm(sols[j]):.3e}')
json.dump(out,open('three_sol.json','w'),indent=1)
