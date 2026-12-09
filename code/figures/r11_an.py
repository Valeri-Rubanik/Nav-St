# copy of r11_an.py: only text strings translated to English (see make_figs.py)
import json,csv,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
print('prev env',json.load(open('audit/r9_reproduce_prev.json')).get('env',{}).get('numpy'),json.load(open('audit/r9_reproduce_prev.json')).get('env',{}).get('scipy'))
C=json.load(open('audit/r11_branch_cusp1024.json'))['res']; R=json.load(open('audit/r11_rich.json'))
rows=[]
def kind(M): return 'L' if M<70 and True else None
for c in C:
    a=c['a']; FR=[f for f in c['folds_refined'] if 'alpha' in f]
    for f in FR:
        r2=[r for r in R if abs(r['a']-a)<1e-9 and abs(r['alpha1024']-f['alpha'])<1e-9]
        d={r['N']:r['alpha'] for r in r2}
        lab='alpha*' if f['M']>3000 else None
        rows.append(dict(a=a,M=f['M'],a1024=f['alpha'],a2048=d.get(2048),a4096=d.get(4096),lam=f['lam'],maxRe=f['maxRe']))
# label low pair: by M within same a: smallest M = L, middle = U
out=[]
for a in sorted({r['a'] for r in rows}):
    rr=sorted([r for r in rows if r['a']==a],key=lambda r:r['M'])
    labs=['alpha_L','alpha_U','alpha*'][:len(rr)] if len(rr)>1 else ['alpha_L']
    if a==0.05: rr.append(dict(a=a,M=9457.0,a1024=0.7477559377,a2048=0.7476785844,a4096=0.7476592511,lam=None,maxRe=None)); labs.append('alpha*')
    for r,l in zip(rr,labs):
        r['fold']=l
        if r['a2048'] and r['a4096']:
            v=[r['a1024'],r['a2048'],r['a4096']]; r['ratio']=(v[0]-v[1])/(v[1]-v[2]); r['alpha_R']=v[2]+(v[2]-v[1])/3; r['shift']=r['alpha_R']-v[0]
        out.append(r)
fam=[c for c in json.load(open('audit/r11_branch_fam1024.json'))['res']]
for c in fam:
    for f in c['folds_refined']:
        if 'alpha' in f: out.append(dict(a=c['a'],fold='alpha*(fam)',M=f['M'],a1024=f['alpha'],lam=f['lam'],maxRe=f['maxRe'],alpha_inf=c['alpha_inf'],window=c['alpha_inf']-f['alpha']))
rf=json.load(open('audit/r11_rich_fam.json')); v=[2.27871008109945]+[r['alpha'] for r in rf]
for r in out:
    if r['fold']=='alpha*(fam)' and r['a']==0.2: r.update(a2048=v[1],a4096=v[2],ratio=(v[0]-v[1])/(v[1]-v[2]),alpha_R=v[2]+(v[2]-v[1])/3)
keys=['a','fold','M','a1024','a2048','a4096','alpha_R','ratio','shift','lam','maxRe','alpha_inf','window']
w=csv.DictWriter(open('audit/r11_folds.csv','w'),fieldnames=keys,extrasaction='ignore'); w.writeheader(); w.writerows(out)
for r in out: print(r['a'],r['fold'],'M=%.1f'%r['M'],'%.10f'%r.get('alpha_R',r['a1024']),'ratio=%s'%('%.3f'%r['ratio'] if r.get('ratio') else '-'),'shift=%s'%('%.2e'%r['shift'] if r.get('shift') else '-'),'W=%s'%('%.3e'%r['window'] if r.get('window') else ''))
# cusps: Delta^(2/3) linear in a, last 2-3 points
def cusp(pairs):
    A=np.array([p[0] for p in pairs]); D=np.array([p[1] for p in pairs])**(2/3); res=[]
    for k in (2,3):
        c=np.polyfit(A[-k:],D[-k:],1); res.append(-c[1]/c[0])
    return res
get=lambda a,l:[r for r in out if r['a']==a and r['fold']==l]
lo=[(a,get(a,'alpha_U')[0]['alpha_R']-get(a,'alpha_L')[0]['alpha_R']) for a in (0.065,0.07,0.0725,0.075,0.076)]
c1=cusp(lo); print('a_c1 (2pt,3pt):',c1, lo)
up=[(a,get(a,'alpha_U')[0]['alpha_R']-get(a,'alpha*')[0]['alpha_R']) for a in (0.06,0.055,0.05,0.045)]
c2=cusp(up); print('a_c2:',c2, up)
# 1024-only cusps for shift
lo1=[(a,get(a,'alpha_U')[0]['a1024']-get(a,'alpha_L')[0]['a1024']) for a in (0.065,0.07,0.0725,0.075,0.076)]; up1=[(a,get(a,'alpha_U')[0]['a1024']-get(a,'alpha*')[0]['a1024']) for a in (0.06,0.055,0.05,0.045)]
print('1024 cusps',cusp(lo1),cusp(up1))
json.dump(dict(ac1=c1,ac2=c2,ac1_1024=cusp(lo1),ac2_1024=cusp(up1)),open('audit/r11_cusps.json','w'))
# bifdiag
P=list(csv.DictReader(open('audit/r10_phase.csv')))
fig,ax=plt.subplots(1,2,figsize=(15,6))
for x in ax:
    aa=[float(p['a']) for p in P if p['alpha_star_hi']]; x.plot(aa,[float(p['alpha_star_hi']) for p in P if p['alpha_star_hi']],'k.-',label='α* (SN, upper fold)')
    ai=[float(p['a']) for p in P if p['alpha_inf']]; x.plot(ai,[float(p['alpha_inf']) for p in P if p['alpha_inf']],'r--',lw=1,label='α_∞')
    for l,s in (('alpha_L','bs-'),('alpha_U','g^-')):
        q=sorted([r for r in out if r['fold']==l],key=lambda r:r['a']); x.plot([r['a'] for r in q],[r.get('alpha_R',r['a1024']) for r in q],s,ms=4,label=l+' (Richardson)')
    q=sorted([r for r in out if r['fold']=='alpha*(fam)'],key=lambda r:r['a']); x.plot([r['a'] for r in q],[r['a1024'] for r in q],'mo',ms=5,label='α* r11 arc (0.175–0.25)')
    x.axvline(np.mean(c1),c='b',ls=':',label=f'cusp a_c1≈{np.mean(c1):.4f}'); x.axvline(np.mean(c2),c='g',ls=':',label=f'cusp a_c2≈{np.mean(c2):.4f}')
    x.axvspan(1.637,1.75,color='0.9'); x.axvspan(0,0.0355,color='0.93')
    x.set_xlabel('a'); x.set_ylabel('α')
b2=json.load(open('audit/r11_big2.json'))
for k,v in b2.items(): ax[0].plot([float(k)],[v[-1]['alpha']],'kx'); 
ax[0].legend(fontsize=7); ax[0].set_title('p=1, σ=0.03: all folds (grey: unresolved / n-turn)')
ax[1].set_xlim(0.03,0.085); ax[1].set_ylim(0.4,1.2); ax[1].set_title('cusp-point region')
plt.tight_layout(); plt.savefig('audit/r11_bifdiag.png',dpi=120)
fig,ax=plt.subplots(1,2,figsize=(14,5.5))
for c in fam:
    p=c['path']; ax[0].semilogx([x['M'] for x in p],[x['alpha']-c['alpha_inf'] if c['alpha_inf'] else np.nan for x in p],'-',label=f"a={c['a']}")
ax[0].set_ylim(-3e-5,3e-5); ax[0].set_xlabel('M'); ax[0].set_ylabel('α−α_∞'); ax[0].legend(fontsize=7); ax[0].set_title('branches α(M), N=1024')
bp=json.load(open('audit/r11_branch_big1024.json'))['res'][0]['path']; ax[1].loglog([x['M'] for x in bp],[x['alpha'] for x in bp],'k-',label='a=1.635 (arc)')
for k,v in b2.items(): ax[1].loglog([x['M'] for x in v],[x['alpha'] for x in v],'-',label=f'a={k} (by n, ends at the n-turn)')
ax[1].set_xlabel('M'); ax[1].set_ylabel('α'); ax[1].legend(fontsize=7); ax[1].set_title('large a')
plt.tight_layout(); plt.savefig('audit/r11_branches.png',dpi=120)
