"""r10: full stationary branch alpha(M) for p=1, sigma=0.03 at given a: bordered Newton sweep in norm n from the low-M plateau to M~3e6.
All folds (sign changes of dalpha/dn) refined by secant; alpha_inf by fit alpha=alpha_inf-B/M+C/M^2 on the top points.
usage: r10_branch.py tag N a_list(comma; continued in order at fixed low n)   start: audit/r9_b_a0.05_a0.05_N1024_fold.npy (a=0.05)"""
import numpy as np, json, sys, time
from r10_br import Br; import r3_newton as rn
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag=sys.argv[1]; N=int(sys.argv[2]); alist=[float(x) for x in sys.argv[3].split(',')]
OUT=f'audit/r10_branch_{tag}.json'; out=dict(N=N,res=[])
br=Br(N,0.05); b=rn.resize(np.load('audit/r9_b_a0.05_a0.05_N1024_fold.npy'),br.K); al=0.7477559377; n=float(np.linalg.norm(b))
while br.M(b)>32:   # go down to the low plateau at a=0.05
    n*=np.exp(-0.03); b,al,_=br.solve(b*n/np.linalg.norm(b),al,n)
blow,alow,nlow=b.copy(),al,n; log(f'low start a=0.05 M={br.M(b):.2f} alpha={al:.6f}')
def refine(br,b0,a0,n0,g0,b1,a1,n1,g1):
    H=[(n0,g0,b0,a0),(n1,g1,b1,a1)]
    for it in range(40):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]
        if gb==ga: break
        nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,min(n0,n1)),max(n0,n1))
        bn,an,inf=br.solve(bb*nn/np.linalg.norm(bb),ab,nn); H.append((nn,inf['dadn'],bn,an))
        if abs(nn-nb)<1e-10*nn: break
    return bn,an,nn,inf
for a in alist:
    t0=time.time(); br=Br(N,a)
    b,al,ii=br.solve(blow,alow,nlow)        # continuation in a on the low branch at fixed n
    if not np.isfinite(al) or ii['res']>1e-8:
        log(f'a={a}: low-branch continuation FAILED res={ii["res"]}'); out['res'].append(dict(a=a,N=N,ok=False,failed='low continuation')); json.dump(out,open(OUT,'w'),indent=1); break
    blow,alow=b.copy(),al
    # move down in n until left of all folds (dalpha/dn<0) on a stable low plateau
    nn=nlow; bd,ad=b.copy(),al
    for k in range(120):
        bd2,ad2,ii=br.solve(bd*nn/np.linalg.norm(bd),ad,nn)
        if not np.isfinite(ad2) or ii['res']>1e-8: break
        bd,ad=bd2,ad2
        if ii['dadn']<0 and br.M(bd)<0.8*br.M(b):
            ev=np.linalg.eigvals(br.J(bd,ad)) if br.K<800 else None
            if ev is None or ev.real.max()<0: break
        if br.M(bd)<4: break
        nn*=np.exp(-0.05)
    b,al=bd,ad
    if np.isfinite(ad): blow,alow,nlow=bd.copy(),ad,float(np.linalg.norm(bd))
    pts=[]; folds=[]; prev=None; ok=True
    step=0.03; bp,ap,np_=b.copy(),al,nn
    while True:
        b1,al1,inf=br.solve(bp*nn/np.linalg.norm(bp),ap+(prev[0]['dadn']*(nn-np_) if prev is not None else 0.0),nn)
        if not np.isfinite(al1) or inf['res']>1e-8:
            if prev is None or step<2e-4: ok=False; break
            step*=0.3; nn=np_*np.exp(step); continue
        b,al=b1,al1; M=br.M(b)
        p=dict(n=nn,alpha=al,M=M,res=inf['res'],dadn=inf['dadn']); pts.append(p)
        if prev is not None and prev[0]['dadn']*p['dadn']<0:
            bf,af,nf,ii=refine(br,prev[1],prev[0]['alpha'],prev[0]['n'],prev[0]['dadn'],b,al,nn,p['dadn'])
            ev=np.linalg.eigvals(br.J(bf,af)) if br.K<800 else None
            folds.append(dict(alpha=af,M=br.M(bf),n=nf,res=ii['res'],kind='min' if prev[0]['dadn']<0 else 'max',lam_min=float(ev[np.argmin(np.abs(ev))].real) if ev is not None else None))
        prev=(p,b.copy()); bp,ap,np_=b.copy(),al,nn
        if M>3e6: break
        rel=abs(p['dadn'])*nn*step/max(abs(al),1e-3)
        step=min(step*1.5,0.03 if M<2e4 else 0.08) if rel<0.05 else step*0.6
        nn=np_*np.exp(step)
    up=[p for p in pts if p['M']>5e4]
    if len(up)>=4:
        Mu=np.array([p['M'] for p in up]); Au=np.array([p['alpha'] for p in up]); c2=np.polyfit(1/Mu,Au,2); ainf=float(c2[2]); B=float(-c2[1])
    else: ainf=B=None
    ev=np.linalg.eigvals(br.J(pts[0]['b'] if False else bd,ad)) if br.K<800 else None
    rec=dict(a=a,N=N,ok=ok,alpha_low_start=ad,M_low=br.M(bd),low_maxRe=float(ev.real.max()) if ev is not None else None,folds=folds,alpha_inf=ainf,B=B,npts=len(pts),M_end=pts[-1]['M'] if pts else None,
             alpha_min_branch=min([p['alpha'] for p in pts] or [np.nan]),pts=pts[::4])
    out['res'].append(rec); json.dump(out,open(OUT,'w'),indent=1)
    log(f'a={a} N={N} ok={ok} folds='+'; '.join(f"{f['kind']} α={f['alpha']:.10f} M={f['M']:.1f} λ={f['lam_min']}" for f in folds)+f' α_inf={ainf} M_end={rec["M_end"]} ({time.time()-t0:.0f}s)')
log('done')
