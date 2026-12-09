# copy of r6_an.py: only text strings translated to English (see make_figs.py)
import json,numpy as np,csv,glob,os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows=[]
for f,src in [('audit/r6_main_part1.json','main'),('audit/r6_main2.json','main'),('audit/r6_conv03.json','conv'),('audit/r6_conv0212.json','conv'),('audit/r6_conv015.json','conv')]:
    if os.path.exists(f): rows+=[dict(r,src=src) for r in json.load(open(f))['rows']]
main=[r for r in rows if r['src']=='main']
sig=sorted({r['sigma'] for r in main},reverse=True)
res={}
for k in [1.0,2.0,4.0]:
    S=[s for s in sig if any(r['sigma']==s and r['k']==k for r in main)]
    q=np.array([np.log([r for r in main if r['sigma']==s and r['k']==k][0]['wxmax']/[r for r in main if r['sigma']==s and r['k']==k][0]['M']) for s in S]); ls=np.log(S)
    loc=list(1+np.diff(q)/np.diff(ls)); fit=1+np.polyfit(ls,q,1)[0] if len(S)>=4 else None
    res[k]=dict(sigmas=S,beta_local=loc,beta_fit=fit,lnq=list(q))
    print('k',k,'sig',S,'\n local',np.round(loc,4),'fit',fit)
# Richardson alpha*
rich={}
for s in [0.03,0.0212132,0.015]:
    F={r['N']:r for r in rows if abs(r['sigma']-s)<1e-9 and r['kind']=='fold'}
    Ns=sorted(F)
    if len(Ns)>=3:
        a=[F[n]['alpha'] for n in Ns[-3:]]; ratio=(a[0]-a[1])/(a[1]-a[2]); R=a[2]+(a[2]-a[1])/3
        Lr=[F[n]['L'] for n in Ns[-3:]]
        rich[s]=dict(N=Ns[-3:],alpha=a,ratio=ratio,R=R,err=abs(a[2]-a[1])/3,L=Lr,L_rel_last=Lr[2]/Lr[1]-1)
    elif len(Ns)==2:
        a=[F[n]['alpha'] for n in Ns]; Lr=[F[n]['L'] for n in Ns]
        rich[s]=dict(N=Ns,alpha=a,R=a[1]+(a[1]-a[0])/3,L=Lr,L_rel_last=Lr[1]/Lr[0]-1)
    print('rich',s,rich.get(s))
json.dump(dict(beta=res,rich=rich),open('audit/r6_beta.json','w'),indent=1,default=float)
keys=['src','sigma','N','kind','k','alpha','n','M','wxmax','L','L_over_dx','sig_over_dx','aw_s_crit','aw0_crit','res','lam_min','lam_min_im','dadn','conv']
w=csv.DictWriter(open('audit/r6_table.csv','w'),fieldnames=keys,extrasaction='ignore'); w.writeheader(); w.writerows(rows)
fig,ax=plt.subplots(1,2,figsize=(12,5))
for k,mk in [(1.0,'o'),(2.0,'s'),(4.0,'^')]:
    ax[0].plot(np.log(res[k]['sigmas']),res[k]['lnq'],mk+'-',ms=6,mfc='none' if k>1 else None,label=f'M={k:g}M*  β_fit={res[k]["beta_fit"]:.4f}' if res[k]['beta_fit'] else f'M={k:g}M*')
ls=np.log(sig); ax[0].plot(ls,res[1.0]['lnq'][0]+(1-0.5)*0-0.5*(ls-ls[0]),'k:',label='slope −1/2 (β=1/2)')
ax[0].set_xlabel('ln σ'); ax[0].set_ylabel('ln(max|ω_x|/M)'); ax[0].legend(fontsize=8); ax[0].set_title('p=1, a=0.5, upper branch near the fold')
F=[r for r in main if r['kind']=='fold']; ax[1].semilogx([r['sigma'] for r in F],[r['alpha'] for r in F],'o-'); ax[1].set_xlabel('σ'); ax[1].set_ylabel('α*(σ)'); ax[1].set_title('fold α*(σ)')
plt.tight_layout(); plt.savefig('audit/r6_beta.png',dpi=120)
