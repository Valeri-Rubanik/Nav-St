import json,numpy as np
R=json.load(open('amin164.json'))['rows']; N=np.array([r['N'] for r in R],float); a=np.array([r['alpha_min'] for r in R])
print('a',a,'fit spreads',[r['fit_spread'] for r in R],'M',[r['M_min'] for r in R]); d=-np.diff(a); print('diffs',d,'ratios',d[:-1]/d[1:],'order',np.log2(d[:-1]/d[1:]))
h=1/N; out={}
out['p2_4096_8192']=a[3]+(a[3]-a[2])/3
out['p2_2048_4096']=a[2]+(a[2]-a[1])/3
q=d[1]/d[2]; out['obs_p']=a[3]+(a[3]-a[2])/(q-1)
out['h2h4_3grid']=np.linalg.solve(np.c_[np.ones(3),h[1:]**2,h[1:]**4],a[1:])[0]
out['h2h4h6_4grid']=np.linalg.solve(np.c_[np.ones(4),h**2,h**4,h**6],a)[0]
out['h2h3_3grid']=np.linalg.solve(np.c_[np.ones(3),h[1:]**2,h[1:]**3],a[1:])[0]
for k,v in out.items(): print(k,'%.9f'%v)
ps={4096:0.056722769345400825,8192:0.05673777751348922,16384:0.05674151329856889}
for n,v in zip(N,a):
  if int(n) in ps: print('FD4-PS(NM=N)',int(n),'%.3e'%(v-ps[int(n)]))
json.dump(dict(alpha=a.tolist(),N=N.tolist(),extrap=out),open('rich164.json','w'),indent=1)
