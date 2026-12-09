import numpy as np, json
def tail(b):
    a=np.abs(b); m=a.max(); K=len(b); t10=a[int(0.9*K):].max()/m
    above=np.nonzero(a/m>1e-10)[0]; kc=int(above.max()) if len(above) else 0
    return t10, a[-20:].max()/m, kc, K
res={}
for N in (1024,2048,4096):
    J=json.load(open(f'loop_arc_N{N}_ds0.005.json')); P=np.load(f'loop_arc_N{N}_ds0.005_profiles.npz')
    rows=[]
    for r in J:
        b=P[f"d{r['dir']}_k{r['k']}"]; t10,tl,kc,K=tail(b); rows.append(dict(dir=r['dir'],k=r['k'],alpha=r['alpha'],M=r['M'],tail10=t10,last20=tl,k_1e10=kc,K=K))
    res[N]=rows
    print('N',N,'K',rows[0]['K'])
    for x in rows:
        if x['dir']<0 and (x['k']%4==0 or 0.17<x['alpha']<0.2): print('  %d %.5f %.4f tail10=%.1e last20=%.1e k(1e-10)=%d'%(x['k'],x['alpha'],x['M'],x['tail10'],x['last20'],x['k_1e10']))
    print('  max tail10 over arc: %.1e'%max(x['tail10'] for x in rows))
json.dump(res,open('loop_spectra.json','w'),indent=0)
