import json,numpy as np
out={}
for N,fs in ((2048,['ed_e2048.json','ed_e2048up.json']),(4096,['ed_e4096dn.json','ed_e4096up.json']),(8192,['ed_e8192dn.json','ed_e8192up.json'])):
    P={}
    for f in fs:
        for p in json.load(open(f))['pts']:
            if p['conv']: P[p['alpha']]=p
    A=np.array(sorted(P)); Y=np.array([P[x]['a_fold'] for x in A]); M=np.array([P[x]['M'] for x in A])
    res={}
    for deg,w in ((2,0.008),(3,0.013),(4,0.03)):
        m=abs(A-0.2853)<=w; c=np.polyfit(A[m],Y[m],deg); r=np.roots(np.polyder(c)); r=r[np.isreal(r)].real; r=r[np.argmin(abs(r-0.2853))]
        res[f'deg{deg}_w{w}']=dict(alpha_e=float(r),a_e=float(np.polyval(c,r)),npts=int(m.sum()),rms=float(np.std(Y[m]-np.polyval(c,A[m]))))
    c2=np.polyfit(A[abs(A-0.2853)<=0.008],Y[abs(A-0.2853)<=0.008],2)
    res['curv_a_e_minus_a_over_dalpha2']=float(-c2[0]); res['M_range']=[float(M.min()),float(M.max())]; res['alphas']=A.tolist()
    out[N]=res; print(N,json.dumps(res,indent=0))
json.dump(out,open('edge_fit.json','w'),indent=1)
