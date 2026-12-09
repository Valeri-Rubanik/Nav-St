# copy of r5_an.py: only text strings translated to English (see make_figs.py)
"""r5: balance-assumption checks on stationary profiles (existing b-coefficient files)"""
import numpy as np, json, glob, sys, csv, scipy.fft as sf
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..')); import r3_newton as rn
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def fields(m,b,FP=8):
    oh=m.b2oh(b); N=m.N; ik=m.ik; mk=m.mask; irf=lambda X,n=N: sf.irfft(X,n=n)
    w=irf(oh); wx=irf(ik*oh); H=irf(m.hm*oh); u=irf(-m.invk*oh)
    big=np.zeros(m.NM//2+1,complex); big[:N//2]=oh[:N//2]; wf=irf(big,m.NM)*m.PAD
    Bh=sf.rfft(np.abs(wf))[:N//2+1]/m.PAD; aw=irf(Bh*m.Gh); nu=m.nulaw(aw)
    q=nu*wx; qx=irf(ik*sf.rfft(q)*mk); s1=H*w; s2=-m.a*u*wx
    # fine interpolation (band-limited) of each field
    def up(f):
        F=sf.rfft(f); G=np.zeros(N*FP//2+1,complex); G[:N//2+1]=F; return sf.irfft(G,N*FP)*FP
    x=-np.pi+2*np.pi*np.arange(N*FP)/(N*FP)
    return x,{k:up(v) for k,v in dict(w=w,wx=wx,aw=aw,nu=nu,q=q,qx=qx,s1=s1,s2=s2).items()}
def analyse(lbl,m,b,meta):
    x,F=fields(m,b); w=F['w']; sig=m.sigma
    iM=np.argmax(np.abs(F['wx'])); x0=x[iM]          # steep zero
    # y measured from x0 into side where |w| grows towards the max
    M=np.abs(w).max(); L=M/np.abs(F['wx']).max()
    side=+1 if np.abs(w[(iM+5)%len(x)])>0 else -1
    y=np.arange(1,len(x)//4)*(x[1]-x[0]); idx=(iM+side*np.arange(1,len(x)//4))%len(x)
    # choose side with larger |w| at y=L
    j=int(L/(x[1]-x[0])); 
    if np.abs(w[(iM-j)%len(x)])>np.abs(w[(iM+j)%len(x)]): idx=(iM-np.arange(1,len(x)//4))%len(x)
    G={k:v[idx] for k,v in F.items()}; aw=np.abs(G['aw'])/m.crit; aw0=F['aw'][iM]/m.crit
    at=lambda yy,f: float(np.interp(yy,y,f))
    r=dict(case=lbl,**meta,x0=float(x0),M=float(M),L=float(L),aw0=float(aw0),
           aw_s2=at(sig/2,aw),aw_s=at(sig,aw),aw_2s=at(2*sig,aw))
    yc=y[np.argmax(aw>=1)] if (aw>=1).any() else np.nan
    r['y_c']=float(yc) if aw0<1 else 0.0; r['y_c_over_sigma']=r['y_c']/sig
    lw=np.log(np.abs(G['w'])); ly=np.log(y); bl=np.gradient(lw,ly)
    def zone(lo,hi):
        k=(y>lo)&(y<hi); 
        if k.sum()<3: return [np.nan]*4
        return [float(bl[k].min()),float(bl[k].max()),float(np.median(bl[k])),int(k.sum())]
    r['b_sig_L2']=zone(sig,L/2); r['b_sig_L']=zone(sig,L); r['b_lt_sig']=zone(y[2],sig); r['b_at_sig']=at(sig,bl)
    # log-correction fit on sig<y<L: lw = c + 0.5 ly + g*ln(ln(1/y)); and free b
    k=(y>sig)&(y<L)
    if k.sum()>5:
        A1=np.c_[np.ones(k.sum()),np.log(np.log(1/y[k]))]; z=lw[k]-0.5*ly[k]; c1,res1=np.linalg.lstsq(A1,z,rcond=None)[:2]
        A2=np.c_[np.ones(k.sum()),ly[k]]; c2,res2=np.linalg.lstsq(A2,lw[k],rcond=None)[:2]
        A3=np.c_[np.ones(k.sum()),ly[k],np.log(np.log(1/y[k]))]; c3,res3=np.linalg.lstsq(A3,lw[k],rcond=None)[:2]
        rms=lambda A,c,zz: float(np.sqrt(np.mean((A@c-zz)**2)))
        r.update(fit_half_gamma=float(c1[1]),fit_half_rms=rms(A1,c1,z),fit_pow_b=float(c2[1]),fit_pow_rms=rms(A2,c2,lw[k]),fit_bg_b=float(c3[1]),fit_bg_gamma=float(c3[2]),fit_bg_rms=rms(A3,c3,lw[k]))
    ks=(y<sig)&(y>y[1]); q=G['q'][ks]; q0=float(F['q'][iM])
    r.update(q0=q0,q_var_lt_sig=float(np.abs(q-q0).max()/abs(q0)),
             s1_over_qx=float(np.median(np.abs(G['s1'][ks]/G['qx'][ks]))),s2_over_qx=float(np.median(np.abs(G['s2'][ks]/G['qx'][ks]))),
             nu_over_nu0_at0=float(F['nu'][iM]/m.nu0))
    return r,(y,bl,aw)
cases=[]
for f in sorted(glob.glob('audit/r5_b_p1_al*_s*_N*.npy')):
    al=float(f.split('_al')[1].split('_')[0]); s=float(f.split('_s')[1].split('_')[0]); N=int(f.split('_N')[1][:-4])
    if al==3.6 and s<0.015: continue      # unconverged chain
    cases.append((f'p1 a{al} s{s:g}',f,N,s,al,1.0))
cases.append(('p1 fold s0.03','FOLD',2048,0.03,None,1.0))
cases.append(('p2 s0.03','audit/r3ca_b_a0.5_N8192_pad4.npy',8192,0.03,0.025,2.0))
for s,N in [(0.03,4096),(0.015,4096),(0.0075,8192),(0.00375,16384)]:
    cases.append((f'p1.5 s{s:g}',f'audit/r3p15_sol_P1.5_al0.025_cr10_s{s:g}_N{N}_pad4.npy',N,s,0.025,1.5))
rows=[];curves={}
for lbl,f,N,s,al,P in cases:
    if f=='FOLD':
        d=json.load(open('audit/r3cl_cont_a0.5_N2048_pad4_M3e6.json')); BS=np.load('audit/r3cl_cont_bs_a0.5_N2048_pad4_M3e6.npy')
        i=int(np.argmin([abs(p['tau']) if p['M']<2000 else 9 for p in d['points']])); b=BS[i]; al=d['points'][i]['alpha']
    else: b=np.load(f)
    m=rn.Model(N,4,s,nu0=1e-3,alpha=al,a=0.5,crit=10.0,delta=2.0,P=P); b=rn.resize(b,m.K)
    res=m.fullres(b)/np.abs(m.field(b)).max()
    r,cv=analyse(lbl,m,b,dict(p=P,alpha=al,sigma=s,N=N,res=float(res))); rows.append(r); curves[lbl]=cv
    print(json.dumps({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()}))
json.dump(rows,open('audit/r5_table.json','w'),indent=1)
flat=[{k:(';'.join(f'{z:.4g}' for z in v) if isinstance(v,list) else v) for k,v in r.items()} for r in rows]
keys=sorted(set().union(*[set(r) for r in flat]),key=lambda k:list(flat[0]).index(k) if k in flat[0] else 99)
w=csv.DictWriter(open('audit/r5_table.csv','w'),fieldnames=keys); w.writeheader(); w.writerows(flat)
fig,ax=plt.subplots(1,2,figsize=(14,5.5))
for lbl,(y,bl,aw) in curves.items():
    s=[r for r in rows if r['case']==lbl][0]['sigma']; P=[r for r in rows if r['case']==lbl][0]['p']
    a_=ax[0] if P==1 else ax[1]; a_.semilogx(y/s,bl,lw=1,label=lbl)
for a_,t in zip(ax,['p=1','p=2, p=1.5 (control)']):
    a_.set_xlim(0.05,30); a_.set_ylim(-0.5,1.5); a_.axvline(1,c='k',ls=':'); a_.axhline(0.5,c='gray',ls='--'); a_.axhline(1/3,c='gray',ls='-.'); a_.axhline(0.4,c='gray',ls=':')
    a_.set_xlabel('y/σ'); a_.set_ylabel('b(y)=dln|ω|/dln y'); a_.set_title(t); a_.legend(fontsize=6)
plt.tight_layout(); plt.savefig('audit/r5_bfy.png',dpi=120)
