"""3.3: two distinct converged solutions at the same norm n (same M) on one grid N=2048 near M~71.4; and fate of the N=2048 side-branch at N=4096/8192."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
P2=np.load('loop_arc_N2048_ds0.005_profiles.npz'); P4=np.load('loop_arc_N4096_ds0.005_profiles.npz')
side=P2['d-1_k48']; phys=P4['d-1_k48']; n=float(np.linalg.norm(side))
out=[]
for N in (2048,4096,8192):
    br=Br(N,1.7,0.03)
    for name,src,a0 in (('side(N2048 k48)',side,0.27881),('phys(N4096 k48)',phys,0.2925)):
        b=rn.resize(src,br.K); b,al,ii=br.solve(b,a0,n); br.m.alpha=al
        a=np.abs(b); r=dict(N=N,start=name,alpha=float(al),M=br.M(b),n=float(np.linalg.norm(b)),res=float(br.m.fullres(b)/br.M(b)),tail10=float(a[int(0.9*br.K):].max()/a.max()))
        out.append(r); np.save(f'two_sol_N{N}_{name[:4]}.npy',b); print(r,flush=True)
    b1=np.load(f'two_sol_N{N}_side.npy'); b2=np.load(f'two_sol_N{N}_phys.npy')
    print(f'  N={N} rel|b_side-b_phys|={np.linalg.norm(b1-b2)/np.linalg.norm(b2):.3e}',flush=True)
json.dump(out,open('two_sol.json','w'),indent=1)
