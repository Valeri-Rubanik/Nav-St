# copy of r8_an.py: only text strings translated to English (see make_figs.py)
import json,numpy as np,csv,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out=[];fig,ax=plt.subplots(1,2,figsize=(12,5))
for tag,P,ref in [('p2',2,1/3),('p15',1.5,0.4)]:
    R=json.load(open(f'audit/r8_{tag}.json'))['rows']; Rm=[r for r in R if not r.get('convcheck')]
    s=np.array([r['sigma'] for r in Rm]); q=np.log([r['wxmax']/r['M'] for r in Rm])
    loc=1+np.diff(q)/np.diff(np.log(s)); fit=1+np.polyfit(np.log(s),q,1)[0]; fit4=1+np.polyfit(np.log(s[-4:]),q[-4:],1)[0]
    oct_=[1+(q[i+2]-q[i])/np.log(s[i+2]/s[i]) for i in range(0,len(s)-2,2)]
    c=[r for r in R if r.get('convcheck')][0]; b=[r for r in Rm if abs(r['sigma']-0.015)<1e-9][0]
    print(tag,'loc',np.round(loc,5),'oct',np.round(oct_,5),'fit',round(fit,5),'fit_last4',round(fit4,5),'drift',round(loc.max()-loc.min(),5))
    print('  conv N: dL/L=%.2e dM/M=%.2e'%(c['L']/b['L']-1,c['M']/b['M']-1),' aw_s_crit min',min(r['aw_s_crit'] for r in Rm),'L/dx min',min(r['L_over_dx'] for r in Rm),'res max',max(r['res'] for r in R),'M',[round(r['M'],1) for r in Rm])
    for i,r in enumerate(Rm): out.append(dict(p=P,sigma=r['sigma'],N=r['N'],M=r['M'],wxmax=r['wxmax'],L=r['L'],L_over_dx=r['L_over_dx'],sig_over_dx=r['sig_over_dx'],aw_s_crit=r['aw_s_crit'],res=r['res'],its=r['its'],beta_local_next=(loc[i] if i<len(loc) else ''),beta_fit=fit))
    out.append(dict(p=P,sigma=c['sigma'],N=c['N'],M=c['M'],wxmax=c['wxmax'],L=c['L'],L_over_dx=c['L_over_dx'],sig_over_dx=c['sig_over_dx'],aw_s_crit=c['aw_s_crit'],res=c['res'],its=c['its'],beta_local_next='convcheck',beta_fit=''))
    ax[0].plot(np.log(s),q-q[0],'o-',label=f'p={P}: β_fit={fit:.4f}'); ax[0].plot(np.log(s),-(1-ref)*(np.log(s)-np.log(s[0])),':',c='gray')
    ax[1].plot(np.sqrt(s[:-1]*s[1:]),loc,'o-',label=f'p={P}'); ax[1].axhline(ref,c='gray',ls=':')
ax[0].set_xlabel('ln σ'); ax[0].set_ylabel('ln(max|ω_x|/M) − const'); ax[0].legend(); ax[1].set_xscale('log'); ax[1].set_xlabel('σ (geometric mean)'); ax[1].set_ylabel('local β'); ax[1].set_title('dashed: 1/(p+1)')
plt.tight_layout(); plt.savefig('audit/r8_beta.png',dpi=120)
w=csv.DictWriter(open('audit/r8_beta.csv','w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
