"""branch alpha(n) at fixed a, sigma by bordered Newton at fixed |b|=n (regular through alpha-folds; fails only at n-turns).
usage: nsweep.py tag a sigma N start_npy start_alpha nmin nmax npts [eig_every]"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag=sys.argv[1]; a,sg=float(sys.argv[2]),float(sys.argv[3]); N=int(sys.argv[4]); b0=np.load(sys.argv[5]); al0=float(sys.argv[6])
nmin,nmax,npts=float(sys.argv[7]),float(sys.argv[8]),int(sys.argv[9]); EV=int(sys.argv[10]) if len(sys.argv)>10 else 4
br=Br(N,a,sg); b0=rn.resize(b0,br.K); n0=float(np.linalg.norm(b0))
grid=np.geomspace(nmin,nmax,npts); pts=[]
for direction in (-1,1):
    g=grid[grid<n0][::-1] if direction<0 else grid[grid>=n0]
    b,al=b0.copy(),al0
    for i,n in enumerate(g):
        b2,a2,ii=br.solve(b*n/np.linalg.norm(b),al,n)
        ok=np.isfinite(a2) and ii['res']<1e-8
        p=dict(n=float(n),alpha=float(a2),M=br.M(b2),res=ii['res'],ok=bool(ok),dadn=ii['dadn'])
        if ok and i%EV==0:
            ev=np.linalg.eigvals(br.J(b2,a2)); p['maxRe']=float(ev.real.max()); p['n_unstable']=int((ev.real>1e-6*np.abs(ev).max()).sum())
        pts.append(p); log(json.dumps(p))
        if not ok: break
        b,al=b2,a2
pts.sort(key=lambda p:p['n'])
ext=[]
for p,q,r in zip(pts[:-2],pts[1:-1],pts[2:]):
    if p['ok'] and q['ok'] and r['ok'] and (q['alpha']-p['alpha'])*(r['alpha']-q['alpha'])<0: ext.append(dict(kind='max' if q['alpha']>p['alpha'] else 'min',n=q['n'],M=q['M'],alpha=q['alpha']))
json.dump(dict(a=a,sigma=sg,N=N,pts=pts,extrema=ext),open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/ns_{tag}.json"),'w'),indent=1)
log('extrema: '+json.dumps(ext)); log('done')
