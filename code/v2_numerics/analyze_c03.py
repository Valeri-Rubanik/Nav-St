import json,numpy as np
out={}
for N in (2048,4096,8192):
    P={}
    for f in (f'ed_c03_{N}.json',f'ed_c03_{N}up.json'):
        for p in json.load(open(f))['pts']:
            if p['conv']: P[p['alpha']]=p
    A=np.array(sorted(P)); Y=np.array([P[x]['a_fold'] for x in A]); res={}
    for deg in ((2,3,4) if N<8192 else (2,3)):
        m=abs(A-0.776)<=(0.009 if deg==2 else 0.03); c=np.polyfit(A[m],Y[m],deg); r=np.roots(np.polyder(c)); r=r[np.isreal(r)].real; r=r[np.argmin(abs(r-0.776))]
        res[f'deg{deg}']=dict(alpha_e=float(r),a_e=float(np.polyval(c,r)),npts=int(m.sum()),rms=float(np.std(Y[m]-np.polyval(c,A[m]))))
    out[N]=res; print(N,res)
json.dump(out,open('edge_fit_sigma0.03.json','w'),indent=1)
