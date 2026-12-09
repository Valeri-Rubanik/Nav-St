"""T-7 B (add-on): drift velocity v=ds/dt from the joined CW=0.05 history; fits v(t)=V(1-exp(-k t)) and linear s=s0+V t on late times."""
import numpy as np, json, scipy.optimize as so
H1=np.load('hist_C_eps0_N2048_CW0.05_unpert.npz'); H2=np.load('hist_C_eps0_N2048_CW0.05_unpert_T60.npz')
t=np.r_[H1['t'],H2['t'][1:]]; s=np.r_[H1['s'],H2['s'][1:]]
edges=np.arange(0,61,2.5); tc=[];v=[]
for a,b in zip(edges[:-1],edges[1:]):
    sel=(t>=a)&(t<=b)
    if sel.sum()>5: p=np.polyfit(t[sel],s[sel],1); tc.append((a+b)/2); v.append(p[0])
tc=np.array(tc); v=np.array(v); o=dict(v_binned=dict(zip([f'{x:.2f}' for x in tc],[float(x) for x in v])))
(V,k),cv=so.curve_fit(lambda tt,V,k: V*(1-np.exp(-k*tt)),tc,v,p0=[3.5e-10,0.1]); o['v_sat_fit']=dict(V=float(V),k=float(k),V_err=float(np.sqrt(cv[0,0])),k_err=float(np.sqrt(cv[1,1])),rel_rms=float(np.sqrt(np.mean((v-V*(1-np.exp(-k*tc)))**2))/V))
# s = V(t - (1-e^{-kt})/k)  (integrated) fit on all
f=lambda tt,V,k: V*(tt-(1-np.exp(-k*tt))/k)
(V2,k2),cv2=so.curve_fit(f,t[t>0.5],s[t>0.5],p0=[V,k]); r=np.log(s[t>0.5])-np.log(f(t[t>0.5],V2,k2))
o['s_integrated_fit']=dict(V=float(V2),k=float(k2),V_err=float(np.sqrt(cv2[0,0])),k_err=float(np.sqrt(cv2[1,1])),rms_log=float(np.sqrt(np.mean(r**2))),rms_log_t_gt5=float(np.sqrt(np.mean(r[t[t>0.5]>5]**2))))
sel=t>=30; p,cv=np.polyfit(t[sel],s[sel],1,cov=True); o['linear_30_60']=dict(V=float(p[0]),V_err=float(np.sqrt(cv[0,0])),s0=float(p[1]))
o['V_in_hNM_per_time']=float(p[0]/(2*np.pi/8192)); o['lambda_shift']=-468320/2048**2
print(json.dumps(o,indent=1)); json.dump(o,open('fit_v.json','w'),indent=1)
