import json,glob,numpy as np
from scipy.optimize import curve_fit
def edgefit(f,known=None):
    d=json.load(open(f)); P=[p for p in d['pts'] if p['conv']]; A=np.array([p['a'] for p in P]); Y=np.array([p['alpha'] for p in P]); last=A.max()
    m=A>last-0.004; fn=lambda a,ae,c,ye: ye+c*np.sqrt(np.maximum(ae-a,0))
    fails=[p['a'] for p in d['pts'] if not p['conv'] and p['a']>last]; nxt=min(fails) if fails else None
    try:
        po,pc=curve_fit(fn,A[m],Y[m],p0=[last+1e-5,2.,Y[m][-1]],maxfev=20000); r=Y[m]-fn(A[m],*po)
        return dict(file=f,sigma=d['sigma'],N=d['N'],a_last=last,a_fail_next=nxt,alpha_last=float(Y[-1]),M_last=P[-1]['M'],a_e_fit=po[0],c=po[1],alpha_e=po[2],npts=int(m.sum()),rms=float(np.sqrt((r**2).mean())))
    except Exception as e: return dict(file=f,a_last=last,err=str(e))
for f in sorted(glob.glob('se_s*N*.json')):
    if 'partial' in f: continue
    print(edgefit(f))
for f in sorted(glob.glob('ns_*.json')):
    d=json.load(open(f)); print(f,'ext:',[(e['kind'],round(e['alpha'],6),round(e['M'],1)) for e in d['extrema']],'fail:',[round(p['M'],1) for p in d['pts'] if not p['ok']])
