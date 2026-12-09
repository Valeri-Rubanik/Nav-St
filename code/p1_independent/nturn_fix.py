"""n-turn alpha by fixed-alpha Newton + quadratic fit of n(alpha); usage: nturn_fix.py N src_N src_k"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
N,SN,SK=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
br=Br(N,1.7,0.03); b=rn.resize(np.load(f'loop_arc_N{SN}_ds0.005_profiles.npz')[f'd-1_k{SK}'],br.K)
al0=[r for r in json.load(open(f'loop_arc_N{SN}_ds0.005.json')) if r['dir']<0 and r['k']==SK][0]['alpha']
def newt(b,al):
    for it in range(15):
        f=br.F(b,al); d=sl.solve(br.J(b,al),-f); b=b+d
        if np.linalg.norm(d)/np.linalg.norm(b)<1e-12: break
    br.m.alpha=al; return b,br.m.fullres(b)/br.M(b),it
rows=[]; t0=time.time()
grid=np.round(al0+np.arange(-0.006,0.0061,0.002),5)
for al in grid:
    bb,rr,it=newt(b,al); a=np.abs(bb); m=a.max()
    rows.append(dict(alpha=float(al),n=float(np.linalg.norm(bb)),M=br.M(bb),res=float(rr),it=it,tail10=float(a[int(0.9*br.K):].max()/m)))
    print('%.5f n=%.6f M=%.5f res=%.0e it=%d tail10=%.1e  t=%.0fs'%(al,rows[-1]['n'],rows[-1]['M'],rr,it,rows[-1]['tail10'],time.time()-t0),flush=True)
A=np.array([r['alpha'] for r in rows]); n=np.array([r['n'] for r in rows]); M=np.array([r['M'] for r in rows])
c=np.polyfit(A,n,2); a0=-c[1]/(2*c[0]); c3=np.polyfit(A,n,3); r=np.roots(np.polyder(c3)); r=r[np.isreal(r)].real; a3=r[np.argmin(abs(r-a0))]
cM=np.polyfit(A,M,2)
print(f'N={N} n-turn alpha quad={a0:.6f} cubic={a3:.6f} M={np.polyval(cM,a0):.5f}')
json.dump(dict(N=N,rows=rows,alpha_quad=a0,alpha_cubic=float(a3),M_turn=float(np.polyval(cM,a0))),open(f'nturn_N{N}.json','w'),indent=1)
