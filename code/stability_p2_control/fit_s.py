"""T-7 B: fits of the unperturbed shift s(t): power law and A(1-exp(-k t)); also residual and max|w| drift.  Uses T<=20 history + restart T20->60."""
import numpy as np, json, scipy.optimize as so, sys
H1=np.load('hist_C_eps0_N2048_CW0.05_unpert.npz'); H2=np.load('hist_C_eps0_N2048_CW0.05_unpert_T60.npz')
t=np.r_[H1['t'],H2['t'][1:]]; s=np.r_[H1['s'],H2['s'][1:]]; res=np.r_[H1['res'],H2['res'][1:]]; mw=np.r_[H1['maxw'],H2['maxw'][1:]]
o=dict(join=dict(s20_before=float(H1['s'][-1]),s20_after=float(H2['s'][0]),res20_before=float(H1['res'][-1]),res20_after=float(H2['res'][0])))
for tt in (5,10,20,30,40,50,60):
    i=np.argmin(abs(t-tt)); o[f's_{tt}']=float(s[i])
o['local_q']={f'{a}-{b}':float(np.log(o[f's_{b}']/o[f's_{a}'])/np.log(b/a)) for a,b in ((5,10),(10,20),(20,40),(40,60),(30,60))}
o['res_max']=float(res.max()); o['t_res_max']=float(t[np.argmax(res)]); o['res_end']=float(res[-1]); o['maxw_drift_end']=float(mw[-1]-1); o['maxw_drift_absmax']=float(np.abs(mw-1).max())
fits={}
for lo,hi in ((5,60),(20,60),(1,60)):
    sel=(t>=lo)&(t<=hi)
    p,cv=np.polyfit(np.log(t[sel]),np.log(s[sel]),1,cov=True); r=np.log(s[sel])-np.polyval(p,np.log(t[sel]))
    fits[f'power_{lo}_{hi}']=dict(q=float(p[0]),q_err=float(np.sqrt(cv[0,0])),rms_log=float(np.sqrt(np.mean(r**2))))
    f=lambda tt,A,k: A*(1-np.exp(-k*tt))
    try:
        (A,k),cv=so.curve_fit(f,t[sel],s[sel],p0=[3e-8,0.02],maxfev=20000); rr=np.log(s[sel])-np.log(np.maximum(f(t[sel],A,k),1e-30))
        fits[f'sat_{lo}_{hi}']=dict(A=float(A),k=float(k),A_err=float(np.sqrt(cv[0,0])),k_err=float(np.sqrt(cv[1,1])),rms_log=float(np.sqrt(np.mean(rr**2))))
    except Exception as e: fits[f'sat_{lo}_{hi}']=str(e)
    # saturation with k fixed to |lambda|=0.1117 -> best A
    k0=468320/2048**2; g=1-np.exp(-k0*t[sel]); A0=float(np.dot(g,s[sel])/np.dot(g,g)); rr=np.log(s[sel])-np.log(A0*g)
    fits[f'sat_fixk0.1117_{lo}_{hi}']=dict(A=A0,rms_log=float(np.sqrt(np.mean(rr**2))))
    # t^2-type: s = c t^2/(1+t/t1)? skip; also A(1-e^{-kt}) on a power fails -> add s = B (e^{kt}-1) (growing exp) check
    try:
        (B,kk),cv=so.curve_fit(lambda tt,B,k: B*(np.exp(k*tt)-1),t[sel],s[sel],p0=[1e-10,0.05],maxfev=20000)
        fits[f'grow_exp_{lo}_{hi}']=dict(B=float(B),k=float(kk),k_err=float(np.sqrt(cv[1,1])))
    except Exception as e: pass
o['fits']=fits
H3=np.load('hist_C_eps0_N1024_CW0.05_unpert_short.npz'); 
for tt in (2,5,10):
    i=np.argmin(abs(H3['t']-tt)); j=np.argmin(abs(t-tt)); o[f'N1024_s_{tt}']=float(H3['s'][i]); o[f'ratio_2048_1024_s_{tt}']=float(s[j]/H3['s'][i])
sel=(H3['t']>=2); p=np.polyfit(np.log(H3['t'][sel]),np.log(H3['s'][sel]),1); o['N1024_q_2_10']=float(p[0]); o['N1024_res_max']=float(H3['res'].max()); o['N1024_maxw_drift']=float(H3['maxw'][-1]-1)
sel=(t>=2)&(t<=10); o['N2048_q_2_10']=float(np.polyfit(np.log(t[sel]),np.log(s[sel]),1)[0])
print(json.dumps(o,indent=1)); json.dump(o,open('fit_s.json','w'),indent=1)
