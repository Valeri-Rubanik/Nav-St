"""r11: pseudo-arclength continuation of stationary branch alpha(M) at fixed a (p=1, sigma=0.03), both directions from a start profile.
usage: r11_branch.py tag N start_npy start_alpha a0 a_list da Mmin Mmax  (start profile at a0 is continued in a at fixed n with step da through a_list)"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, os, scipy.linalg as sl
from r10_br import Br, fold as rfold; import r3_newton as rn
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,N,snpy,sal,a0,alist,da,Mmin,Mmax=sys.argv[1],int(sys.argv[2]),sys.argv[3],float(sys.argv[4]),float(sys.argv[5]),[float(x) for x in sys.argv[6].split(',')],float(sys.argv[7]),float(sys.argv[8]),float(sys.argv[9])
OUT=f'audit/r11_branch_{tag}.json'; out=dict(N=N,res=[]); MAXST=int(os.environ.get('MAXST','1500'))
br=Br(N,a0); b=rn.resize(np.load(snpy),br.K); al=sal; n=float(np.linalg.norm(b))
b,al,ii=br.solve(b,al,n); log(f'start a0={a0} N={N} M={br.M(b):.1f} alpha={al:.8f} res={ii["res"]:.1e}')
def tangent(br,b,al,tp,sc):
    J=br.J(b,al); fa=br.Fa(b); K=br.K; A=np.zeros((K+1,K+1)); A[:K,:K]=J; A[:K,K]=fa; A[K,:K]=tp[:K]/sc; A[K,K]=tp[K]
    z=sl.solve(A,np.r_[np.zeros(K),1.0]); z[:K]/=sc; z/=np.linalg.norm(np.r_[z[:K]*sc,z[K]]); return z  # tangent in metric (b/sc, alpha)
def corr(br,b,al,bp,ap,t,ds,sc):
    K=br.K
    for it in range(12):
        J=br.J(b,al); f=br.F(b,al); fa=br.Fa(b); g=np.dot(t[:K]*sc,(b-bp)/sc)+t[K]*(al-ap)-ds
        A=np.zeros((K+1,K+1)); A[:K,:K]=J; A[:K,K]=fa; A[K,:K]=t[:K]; A[K,K]=t[K]
        d=sl.solve(A,-np.r_[f,g]); b=b+d[:K]; al=al+d[K]
        if np.linalg.norm(d[:K])/np.linalg.norm(b)<1e-11 and abs(d[K])<1e-11: break
    br.m.alpha=al; rr=br.m.fullres(b)/br.M(b); return b,al,rr,it
def arc(br,b,al,direction):
    sc=np.linalg.norm(b); K=br.K
    t=tangent(br,b,al,np.r_[b/np.linalg.norm(b)**2*sc,0.0],sc)   # initial: increasing n
    if direction<0: t=-t
    pts=[]; ds=0.02; k=0; bprev=b.copy()
    while k<MAXST:
        sc=np.linalg.norm(b); b1,a1,rr,it=corr(br,b+ds*t[:K]*sc,al+ds*t[K],b,al,t,ds,sc)
        if not np.isfinite(a1) or rr>1e-8 or it>=11:
            ds*=0.4
            if ds<1e-6: log('  arc: step underflow'); break
            continue
        t1=tangent(br,b1,a1,t,np.linalg.norm(b1))
        if np.dot(t1,t)<0: t1=-t1
        b,al,t=b1,a1,t1; k+=1; M=br.M(b); n=float(np.linalg.norm(b))
        p=dict(alpha=al,M=M,n=n,ta=float(t[K]),tn=float(np.dot(b,t[:K])/n),res=float(rr))
        if k%3==0 and K<800:
            ev=np.linalg.eigvals(br.J(b,al)); p['maxRe']=float(ev.real.max()); p['lam']=float(ev[np.argmin(np.abs(ev))].real)
        if pts and pts[-1]['ta']*p['ta']<0:
            try:
                bf,af,nf,inf,okf=rfold(br,bprev,pts[-1]['alpha'],pts[-1]['n']); evf=np.linalg.eigvals(br.J(bf,af)) if K<800 else None
                FR.append(dict(alpha=af,M=br.M(bf),n=nf,res=inf['res'],conv=okf,lam=float(evf[np.argmin(np.abs(evf))].real) if evf is not None else None,maxRe=float(evf.real.max()) if evf is not None else None))
                np.save(f'audit/r11_b_{tag}_a{br_a:g}_N{N}_fold{len(FR)}.npy',bf)
            except Exception as ex: FR.append(dict(failed=str(ex)))
        pts.append(p); bprev=b.copy()
        if M<Mmin or M>Mmax: break
        ds=min(ds*1.4,0.06) if it<=3 else (ds*0.7 if it>=6 else ds)
    return pts
def folds_of(pts):
    F=[]
    for p,q in zip(pts[:-1],pts[1:]):
        for key,kind in (('ta','alpha-fold'),('tn','n-turn')):
            if p[key]*q[key]<0:
                w=p[key]/(p[key]-q[key]); F.append(dict(type=kind,alpha=p['alpha']+w*(q['alpha']-p['alpha']),M=p['M']*(q['M']/p['M'])**w,
                    sense=('min' if (q['alpha']-p['alpha'])*0==0 and p[key]<0 else 'max') if key=='ta' else '',lam=q.get('lam',p.get('lam'))))
    return F
cur=a0; bb,aa=b,al
for a in alist:
    while abs(cur-a)>1e-12:
        cur=cur+np.sign(a-cur)*min(da,abs(a-cur)); br=Br(N,cur); bb2,aa2,ii=br.solve(bb,aa,n)
        if not np.isfinite(aa2) or ii['res']>1e-8: log(f'a-continuation FAILED at a={cur} res={ii["res"]}'); json.dump(out,open(OUT,'w'),indent=1); sys.exit()
        bb,aa=bb2,aa2
    t0=time.time(); br=Br(N,a); br_a=a; FR=[]
    dn=arc(br,bb.copy(),aa,-1); up=arc(br,bb.copy(),aa,+1)
    pts=dn[::-1]+[dict(alpha=aa,M=br.M(bb),n=n,ta=np.nan,tn=np.nan,res=0)]+up
    pts=sorted(pts,key=lambda p:0) # keep path order
    F=folds_of(dn[::-1])+folds_of(up)
    # ta sign of reversed down-branch flips; recompute senses by local alpha extremum
    path=dn[::-1]+up; F=[]
    for i in range(1,len(path)-1):
        A0,A1,A2=path[i-1]['alpha'],path[i]['alpha'],path[i+1]['alpha']
        if (A1-A0)*(A2-A1)<0: F.append(dict(type='alpha-fold',kind='max' if A1>A0 else 'min',alpha=A1,M=path[i]['M'],lam=path[i].get('lam'),i=i))
        n0,n1,n2=path[i-1]['n'],path[i]['n'],path[i+1]['n']
        if (n1-n0)*(n2-n1)<0: F.append(dict(type='n-turn',alpha=A1,M=path[i]['M'],i=i))
    up_hi=[p for p in path if p['M']>5e4]; ainf=None
    if len(up_hi)>=4:
        Mu=np.array([p['M'] for p in up_hi]); Au=np.array([p['alpha'] for p in up_hi]); ainf=float(np.polyfit(1/Mu,Au,2)[2])
    rec=dict(a=a,N=N,folds=F,folds_refined=FR,alpha_inf=ainf,Mrange=[path[0]['M'],path[-1]['M']] if path else None,path=path); out['res'].append(rec); json.dump(out,open(OUT,'w'),indent=1)
    log(f'a={a} N={N} M:[{path[0]["M"]:.1f},{path[-1]["M"]:.3g}] npts={len(path)} folds: '+'; '.join(f"{f['type']}{'/'+f.get('kind','')} α={f['alpha']:.8f} M={f['M']:.1f}" for f in F)+' | refined: '+'; '.join(f"α={f.get('alpha',0):.10f} M={f.get('M',0):.1f} λ={f.get('lam')} conv={f.get('conv')}" for f in FR)+f' α_inf={ainf} ({time.time()-t0:.0f}s)')
log('done')
