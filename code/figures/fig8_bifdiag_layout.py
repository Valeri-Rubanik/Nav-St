# Figure 8 (layout of version 3); derived from the version-2 figure script with English labels.
# ONLY the positions of three annotations / the inset axes are changed (to remove overlapping labels); data, curves, text and numbers are unchanged.
# Run from data/ (reads audit/r10_phase.csv, audit/r11_folds.csv read-only); writes r12_bifdiag_final_v3_en_layout.png in the current directory.
import csv,json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
cr=10.0; rows=[]
P=list(csv.DictReader(open('audit/r10_phase.csv')))
for p in P:
    if p['alpha_star_hi'] and p['alpha_inf'] and p['src'] and 'branch' not in p['src']:
        rows.append(dict(a=float(p['a']),curve='alpha_star',alpha=float(p['alpha_star_hi']),src='r9/r10 '+p['src']))
        rows.append(dict(a=float(p['a']),curve='alpha_inf',alpha=float(p['alpha_inf']),src='r9/r10 '+p['src']))
for p in P:
    if p['alpha_inf'] and 'branch' in (p['src'] or '') and 0.036<=float(p['a'])<0.045: rows.append(dict(a=float(p['a']),curve='alpha_inf',alpha=float(p['alpha_inf']),src='r10 branch N=1024'))
F=list(csv.DictReader(open('audit/r11_folds.csv')))
have={(r['a'],r['curve']) for r in rows}
for f in F:
    a=float(f['a']); v=float(f['alpha_R']) if f['alpha_R'] else float(f['a1024'])
    if f['fold'] in('alpha_L','alpha_U'): rows.append(dict(a=a,curve=f['fold'],alpha=v,src='r11 Richardson' if f['alpha_R'] else 'r11 N=1024'))
    if f['fold']=='alpha*(fam)' and (a,'alpha_star') not in have:
        rows.append(dict(a=a,curve='alpha_star',alpha=v,src='r11 arc N=1024' if a!=0.2 else 'r11 Richardson'))
        rows.append(dict(a=a,curve='alpha_inf',alpha=v+float(f['window']),src='r11 arc N=1024'))
for f in F:
    if f['fold']=='alpha*' and (float(f['a']),'alpha_star') not in {(r['a'],r['curve']) for r in rows}:
        rows.append(dict(a=float(f['a']),curve='alpha_star',alpha=float(f['alpha_R']),src='r11 Richardson'))
rows.append(dict(a=1.635,curve='alpha_star',alpha=0.9245453039,src='r10 N=1024')); rows.append(dict(a=1.635,curve='alpha_inf',alpha=0.92833,src='r11 N=1024'))
for a_,v_,src_ in ((1.637,0.85473,'r13 N=2048'),(1.6378,0.79691,'r14 N=4096'),(1.637875,0.77782,'r13 N=2048')):
    rows.append(dict(a=a_,curve='alpha_star',alpha=v_,src=src_))
for r in rows: r['alpha_over_crit']=r['alpha']/cr
pass  # v2: csv not rewritten
def cur(c): q=sorted([r for r in rows if r['curve']==c],key=lambda r:r['a']); return np.array([r['a'] for r in q]),np.array([r['alpha'] for r in q])/cr
aS,S=cur('alpha_star'); aI,I=cur('alpha_inf'); aL,L=cur('alpha_L'); aU,U=cur('alpha_U')
# lower boundary of stable plateau existence: min(alpha_L, alpha*)
ag=np.union1d(aS,aL); lo=np.array([min([v for v in (np.interp(x,aS,S) if aS[0]<=x else np.inf, np.interp(x,aL,L) if aL[0]<=x<=aL[-1] else np.inf)]) for x in ag])
plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(11,6.8))
top=0.45; ax.fill_between(ag,0,lo,color='#f4cccc',alpha=.7,lw=0,label='no steady plateau')
ia=np.interp(ag,aI,I); ax.fill_between(ag,lo,ia,color='#fff2b3',alpha=.9,lw=0,label='bistability')
ax.fill_between(ag,ia,top,color='#d9ead3',alpha=.7,lw=0,label='stable plateau')
ax.plot(aS,S,'k-',lw=2,label='α*: fold (saddle-node)'); ax.plot(aI,I,'--',c='#c00000',lw=1.3,label='α_∞')
ax.plot(aL,L,'-',c='#1f4e9e',lw=2,label='α_L: lower fold'); ax.plot(aU,U,'-',c='#2e7d32',lw=2,label='α_U: middle fold')
for ac,e,nm,yy in ((0.0772,0.0001,'a_c1 = 0.0772 ± 0.0001',np.interp(0.0772,aL,L)),(0.0433,0.0005,'a_c2 = 0.0433 ± 0.0005',np.interp(0.0433,aU,U))):
    ax.errorbar([ac],[yy],xerr=[e],fmt='D',ms=8,mfc='w',mec='k',c='k',zorder=5); ax.annotate('cusp point '+nm,(ac,yy),xytext=(ac+0.05,yy-0.06),fontsize=10,arrowprops=dict(arrowstyle='-',lw=.7))
ae=1.637862; ax.axvline(ae,c='0.3',ls=':',lw=1)
xx=np.linspace(1.60,ae,200); ax.plot(xx,(0.77607+2.55*np.sqrt(ae-xx))/cr,c='0.45',lw=1,ls='--',label='local fit α_e + 2.55·√(a_e − a)')
ax.annotate('vertical edge\na_e = 1.637862 ± 0.000003',(ae,0.0776),xytext=(1.16,0.415),fontsize=9,arrowprops=dict(arrowstyle='->',lw=.7))
for a_,amin,nts in ((1.64,0.0567428,(0.75373,)),(1.7,0.063160,(0.092457,0.18570,0.450526))):
    ax.plot([a_,a_],[amin/cr,top],c='#7b3294',lw=2.2,solid_capstyle='butt'); ax.plot([a_],[amin/cr],'v',c='#7b3294',ms=7)
    for nt in nts: ax.plot([a_],[nt/cr],'o',mfc='w',mec='#7b3294',ms=5)
ax.plot([],[],c='#7b3294',lw=2.2,label='closed loop (isola): α ≥ α_min')
ax.plot([],[],'o',mfc='w',mec='#7b3294',ms=5,label='turning point in n')
ax.text(1.715,0.18,'isola only\n(a = 1.64, 1.7)',fontsize=8.5,va='center')
ax.add_patch(Rectangle((0,0),0.035,top,hatch='\\\\\\',fill=False,ec='0.4',lw=0)); ax.text(0.04,0.435,'← a ≤ 0.035: not resolved',fontsize=9)
ax.annotate('minimum of SN window\na ≈ 0.17 ± 0.01',(0.17,np.interp(0.17,aS,S)),xytext=(0.30,0.19),fontsize=10,arrowprops=dict(arrowstyle='->',lw=.8))
ax.set_xlim(0,1.85); ax.set_ylim(0,top); ax.set_xlabel('a'); ax.set_ylabel('α / crit')
ax.set_title('Bifurcation diagram: p = 1, σ = 0.03, crit = 10, ν₀ = 10⁻³, δ = 2 (r9–r14)')
ax.legend(loc='upper left',bbox_to_anchor=(1.0,1.0),fontsize=9,frameon=False)
ins=fig.add_axes([0.610,0.17,0.14,0.25]); m=np.isin(aS,aI)
dI={round(a,5):v for a,v in zip(aI,I)}; pp=[(a,(dI[round(a,5)]-v)*cr) for a,v in zip(aS,S) if round(a,5) in dI and dI[round(a,5)]>v]; ins.semilogy([p[0] for p in pp],[p[1] for p in pp],'k.-',ms=4)
ins.axvline(0.17,c='0.5',ls=':'); ins.set_xlabel('a',fontsize=9); ins.set_ylabel('α_∞ − α*',fontsize=9); ins.tick_params(labelsize=8); ins.set_title('SN window (log)',fontsize=9)
z=fig.add_axes([0.42,0.17,0.12,0.25]); z.fill_between(ag,0,lo,color='#f4cccc',lw=0); z.fill_between(ag,lo,ia,color='#fff2b3',lw=0); z.fill_between(ag,ia,1,color='#d9ead3',lw=0)
z.plot(aS,S,'k-',lw=1.5); z.plot(aL,L,c='#1f4e9e',lw=1.5); z.plot(aU,U,c='#2e7d32',lw=1.5); z.plot([0.0772,0.0433],[np.interp(0.0772,aL,L),np.interp(0.0433,aU,U)],'D',mfc='w',mec='k')
z.set_xlim(0.036,0.085); z.set_ylim(0.04,0.125); z.tick_params(labelsize=8); z.set_title('cusp-point region (bistability in yellow)',fontsize=8)
fig.text(0.07,0.005,'Pink: no steady plateau. This is not the fate of particular initial data: subcritical data (e.g. sin x at a = 1.7) decay for every α. σ = 0.03 only. Redrawn from r10–r14 CSV files and updated with the v2 n-turns and edge; no new runs of the diagram.',fontsize=8.5,color='0.3'); fig.savefig('r12_bifdiag_final_v3_en_layout.png',dpi=200,bbox_inches='tight')
print(len(rows))
