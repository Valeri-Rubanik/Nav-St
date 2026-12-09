# copy of r9_chat.py: only text strings translated to English (see make_figs.py)
import numpy as np, json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
a=np.array([0.1,0.25,0.5,0.6,0.75,0.85,0.9]); c=np.array([0.2531592758,0.4354113729,0.5753440385,0.6078707864,0.6416873592,0.6561709869,0.6612976560]); e=np.array([5.3e-10,6.8e-10,3.1e-10,3.0e-10,1.3e-10,3.5e-10,2.6e-10])
loc=np.diff(np.log(c))/np.diff(np.log(a)); out=dict(local_exponent=dict(zip([f'{a[i]}-{a[i+1]}' for i in range(6)],loc.tolist())))
forms={'hyperbolic c_inf*a/(a+a0)':(lambda x,ci,a0: ci*x/(x+a0),[0.8,0.2]),
       'exp c_inf*(1-exp(-a/a0))':(lambda x,ci,a0: ci*(1-np.exp(-x/a0)),[0.7,0.3]),
       'Hill c_inf*a^g/(a^g+a0^g)':(lambda x,ci,a0,g: ci*x**g/(x**g+a0**g),[0.8,0.2,1.0]),
       'power c0*a^g':(lambda x,c0,g: c0*x**g,[0.7,0.4]),
       'tanh c_inf*tanh((a/a0)^g)':(lambda x,ci,a0,g: ci*np.tanh((x/a0)**g),[0.7,0.3,1.0])}
fx=np.linspace(0.02,1.0,300); fig,ax=plt.subplots(1,2,figsize=(12,5)); ax[0].plot(a,c,'ko',label='ĉ (Richardson, ±≤7e-10)')
for nm,(f,p0) in forms.items():
    p,_=curve_fit(f,a,c,p0=p0,maxfev=20000); r=c-f(a,*p); out[nm]=dict(params=p.tolist(),rms=float(np.sqrt(np.mean(r**2))),maxabs=float(np.abs(r).max()),max_rel=float(np.abs(r/c).max()),npar=len(p),dof=len(a)-len(p),pred_a1=float(f(1.0,*p)))
    ax[0].plot(fx,f(fx,*p),lw=1,label=f'{nm}: rms {out[nm]["rms"]:.1e}'); ax[1].plot(a,r,'o-',ms=4,label=nm)
ax[0].set_xlabel('a'); ax[0].set_ylabel('ĉ = Mα/crit²'); ax[0].legend(fontsize=7); ax[0].set_title('p=2, σ=0.03: ĉ(a)')
ax[1].axhline(0,c='k',lw=0.5); ax[1].set_xlabel('a'); ax[1].set_ylabel('residual'); ax[1].legend(fontsize=7); ax[1].set_title('residuals (data accuracy ~1e-9)')
plt.tight_layout(); plt.savefig('audit/r9_chat.png',dpi=120); json.dump(out,open('audit/r9_chat.json','w'),indent=1)
print('local exponents',np.round(loc,4))
for k,v in out.items():
    if k!='local_exponent': print('%-30s rms=%.2e maxrel=%.2e npar=%d params=%s c(1)=%.4f'%(k,v['rms'],v['max_rel'],v['npar'],np.round(v['params'],4),v['pred_a1']))
