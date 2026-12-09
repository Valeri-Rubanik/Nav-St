import json,numpy as np
out={}
for N,fs in ((2048,['ed_s015_2048.json','ed_s015_2048up.json']),(4096,['ed_s015_4096.json','ed_s015_4096up.json']),(8192,['ed_s015_8192.json','ed_s015_8192up.json'])):
    P={}
    for f in fs:
        for p in json.load(open(f))['pts']:
            if p['conv']: P[p['alpha']]=p
    A=np.array(sorted(P)); Y=np.array([P[x]['a_fold'] for x in A]); M=np.array([P[x]['M'] for x in A]); res={}
    for deg in (2,3,4):
        if deg>=len(A)-1: continue
        m=abs(A-0.487)<=(0.008 if deg==2 else 0.03); 
        if m.sum()<=deg+1: m=abs(A-0.487)<=0.03
        c=np.polyfit(A[m],Y[m],deg); r=np.roots(np.polyder(c)); r=r[np.isreal(r)].real; r=r[np.argmin(abs(r-0.487))]
        res[f'deg{deg}']=dict(alpha_e=float(r),a_e=float(np.polyval(c,r)),npts=int(m.sum()),rms=float(np.std(Y[m]-np.polyval(c,A[m]))))
    res['alphas']=A.tolist(); res['Mrange']=[float(M.min()),float(M.max())]; out[N]=res; print(N,{k:v for k,v in res.items() if k!='alphas'})
json.dump(out,open('edge_fit_sigma0.015.json','w'),indent=1)
