import os as _os
from kmodel import *
N=1024
fo=json.load(open('fold_N1024.json'))
for ell,fn in ((0.0,None),(0.3,'fold_N1024_ell0.300.npy')):
    br=KBr(N,0.5,ell); 
    r=[x for x in fo if abs(x['ell']-ell)<1e-9][0]
    if fn is None:
        tag=f'a0.5_N{N}_pad4'; b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy")),br.K)
    else: b=np.load(fn)
    n0=r['n']; a0=r['alpha']; out=[]
    for fac in (0.9,0.95,1.0,1.05,1.1,1.2):
        bb,al,inf=br.solve(b*fac,a0,n0*fac); out.append((fac,float(f"{al:.6f}"),float(f"{inf['dadn']:.2e}")))
    log(f'ell={ell}: '+str(out))
