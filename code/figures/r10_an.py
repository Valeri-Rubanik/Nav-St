# copy of r10_an.py: only text strings translated to English (see make_figs.py)
import json,csv,os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def rich(v): return v[2]+(v[2]-v[1])/3,(v[0]-v[1])/(v[1]-v[2])
W={}  # a -> dict(alpha_star, alpha_inf, window, ratio, src)
for r in csv.DictReader(open('audit/r9_phase.csv')):
    if r.get('alpha_star') not in (None,''): W[round(float(r['a']),4)]=dict(alpha_star=float(r['alpha_star']),alpha_inf=float(r['alpha_inf']),window=float(r['window']),src=r['src_N'],ratio=None)
for f in ['audit/r10_big2.json','audit/r10_big.json','audit/r10_a0.125.json','audit/r10_small.json','audit/r10_mid.json','audit/r10_mid2.json']:
    if not os.path.exists(f): continue
    R=[r for r in json.load(open(f))['rows'] if 'failed' not in r]
    for a in sorted({r['a'] for r in R}):
        D={r['N']:r for r in R if r['a']==a}
        if all(n in D for n in (1024,2048,4096)) or all(n in D for n in (1024,2048)):
            if 4096 not in D: W[round(a,4)]=dict(alpha_star=D[2048]['alpha_star'],alpha_inf=D[2048]['alpha_inf'],window=D[2048]['window'],src='N=2048 (no Rich)',ratio=None); continue
            s,rs=rich([D[n]['alpha_star'] for n in (1024,2048,4096)]); i,ri=rich([D[n]['alpha_inf'] for n in (1024,2048,4096)])
            W[round(a,4)]=dict(alpha_star=s,alpha_inf=i,window=i-s,ratio=rs,ratio_inf=ri,src='Richardson r10',M_star=D[1024]['M_star'],Ldx=D[1024]['L_over_dx_fold'],lam=max(abs(D[n]['lam_min']) for n in D),w1024=D[1024]['window'])
A=np.array(sorted(W)); w=np.array([W[a]['window'] for a in A]); s=np.array([W[a]['alpha_star'] for a in A])
print('W1 table'); [print(f"{a:6.4f} α*={W[a]['alpha_star']:.10f} α∞={W[a]['alpha_inf']:.10f} W1={W[a]['window']:.4e} {W[a]['src']} ratio={W[a].get('ratio')}") for a in A]
ext=[]
for i in range(1,len(A)-1):
    if (w[i]-w[i-1])*(w[i+1]-w[i])<0:
        x=A[i-1:i+2]; y=w[i-1:i+2]; c=np.polyfit(x,y,2); av=-c[1]/(2*c[0]); cl=np.polyfit(x,np.log(y),2); avl=-cl[1]/(2*cl[0])
        ext.append(dict(kind='min' if c[0]>0 else 'max',a_vertex=av,a_vertex_log=avl,err=abs(av-avl)+0.0,window_vertex=float(np.polyval(c,av)),triple=x.tolist()))
print('W1 extrema:',ext)
# S-region from branch sweeps
S={}
for f,tag in [('audit/r10_branch_up1024.json','1024'),('audit/r10_branch_down5.json','1024'),('audit/r10_branch_n2048b.json','2048')]:
    if not os.path.exists(f): continue
    for r in json.load(open(f))['res']:
        fo=r.get('folds',[]); d=S.setdefault((round(r['a'],4),tag),{})
        mins=[x for x in fo if x['kind']=='min']; maxs=[x for x in fo if x['kind']=='max']
        lowfold=[x for x in mins if x['M']<200]; hifold=[x for x in mins if x['M']>=200]
        d.update(alpha_L=lowfold[0]['alpha'] if lowfold else None,M_L=lowfold[0]['M'] if lowfold else None,alpha_U=maxs[0]['alpha'] if maxs else None,M_U=maxs[0]['M'] if maxs else None,
                 alpha_hi=hifold[0]['alpha'] if hifold else None,alpha_inf=r.get('alpha_inf'),nfolds=len(fo),ok=r.get('ok'))
print('S-region'); [print(k,v) for k,v in sorted(S.items())]
rows=[]
allA=sorted(set(A.tolist())|{k[0] for k in S})
for a in allA:
    d=dict(a=a); w1=W.get(a)
    if w1: d.update(alpha_star_hi=w1['alpha_star'],alpha_inf=w1['alpha_inf'],window_SN=w1['window'],src=w1['src'])
    s1=S.get((a,'1024'),{})
    if s1:
        d.update(alpha_L_1024=s1['alpha_L'],M_L=s1['M_L'],alpha_U_1024=s1['alpha_U'],M_U=s1['M_U'],nfolds_1024=s1['nfolds'])
        if 'alpha_inf' not in d and s1.get('alpha_inf'): d['alpha_inf']=s1['alpha_inf']; d['src']='branch N=1024'
        if s1.get('alpha_hi') and 'alpha_star_hi' not in d: d['alpha_star_hi']=s1['alpha_hi']
    s2=S.get((a,'2048'),{})
    if s2: d.update(alpha_L_2048=s2['alpha_L'],alpha_U_2048=s2['alpha_U'])
    cands=[x for x in [d.get('alpha_L_1024'),d.get('alpha_star_hi')] if x]
    if cands and d.get('alpha_inf'): d['alpha_min_stable']=min(cands); d['window_bistable']=d['alpha_inf']-d['alpha_min_stable']
    rows.append(d)
keys=['a','src','alpha_star_hi','alpha_inf','window_SN','alpha_L_1024','M_L','alpha_U_1024','M_U','nfolds_1024','alpha_L_2048','alpha_U_2048','alpha_min_stable','window_bistable']
wr=csv.DictWriter(open('audit/r10_phase.csv','w'),fieldnames=keys,extrasaction='ignore'); wr.writeheader(); wr.writerows(rows)
json.dump(dict(W1=W,extrema=ext,S={f'{k[0]}_{k[1]}':v for k,v in S.items()}),open('audit/r10_phase.json','w'),indent=1,default=float)
fig,ax=plt.subplots(1,2,figsize=(14,5.5))
ax[0].plot(A,s,'k.-',label='α* (fold of the upper segment, Richardson)')
ai=[r['a'] for r in rows if r.get('alpha_inf')]; ax[0].plot(ai,[r['alpha_inf'] for r in rows if r.get('alpha_inf')],'r--',lw=1,label='α_∞')
aL=[r['a'] for r in rows if r.get('alpha_L_1024')]; ax[0].plot(aL,[r['alpha_L_1024'] for r in rows if r.get('alpha_L_1024')],'bs-',ms=4,label='α_L lower fold (N=1024)')
aU=[r['a'] for r in rows if r.get('alpha_U_1024')]; ax[0].plot(aU,[r['alpha_U_1024'] for r in rows if r.get('alpha_U_1024')],'g^-',ms=4,label='α_U (max) (N=1024)')
ax[0].plot([0],[0],'ks',label='a=0: no plateau'); ax[0].axvspan(0,0.0355,color='0.9',label='a<0.036: unresolved (FLAG)')
ax[0].set_xlabel('a'); ax[0].set_ylabel('α'); ax[0].legend(fontsize=7); ax[0].set_title('p=1, σ=0.03: folds of the stationary branch')
ax[1].semilogy(A,w,'o-',label='saddle-node window α_∞−α* (Richardson)')
ab=[r['a'] for r in rows if r.get('window_bistable') and r.get('alpha_L_1024')]; ax[1].semilogy(ab,[r['window_bistable'] for r in rows if r.get('window_bistable') and r.get('alpha_L_1024')],'s-',label='bistability α_∞−min(α_L,α*) (N=1024)')
for e in ext: ax[1].axvline(e['a_vertex'],c='gray',ls=':')
ax[1].set_xlabel('a'); ax[1].set_ylabel('window width'); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig('audit/r10_phase.png',dpi=120)
