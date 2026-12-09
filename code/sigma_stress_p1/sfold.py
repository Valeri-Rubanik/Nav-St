"""sigma-continuation of one fold at fixed a, p=1 (sbr = r10_br with sigma argument).
usage: sfold.py tag a start_npy start_alpha steps [upper=0|1] [edge=0|1]
 steps: comma list sigma:N ; a step whose sigma ends with '*' is a RECORD point (eig, optional upper branch/window, optional edge march).
 continuity guard: M ratio to previous step must be in [0.5,2] (else flagged JUMP)."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, os, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br, fold, eig0
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,a,snpy,sal,steps=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(sys.argv[4]),sys.argv[5].split(',')
UP=len(sys.argv)>6 and sys.argv[6]=='1'; EDGE=len(sys.argv)>7 and sys.argv[7]=='1'
OUT=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/sf_{tag}.json"); out=dict(a=a,start=snpy,rows=[],edge=[])
b=np.load(snpy); al=sal; Mprev=None
def upper(br,b,al,n,Ms):
    up=[]; bu,au,nu_=b,al,n
    for k in (4,16,64,256):
        T=Ms*k
        if T>4e6: break
        n_try=nu_*T/br.M(bu)
        for it in range(20):
            bu,au,ii=br.solve(bu*n_try/np.linalg.norm(bu),au,n_try); Mc=br.M(bu)
            if abs(Mc/T-1)<1e-7: break
            n_try*=T/Mc
        nu_=n_try; up.append(dict(M=Mc,alpha=au,res=ii['res']))
    Mu=np.array([u['M'] for u in up]); Au=np.array([u['alpha'] for u in up])
    c2=np.polyfit(1/Mu,Au,2) if len(up)>=3 else [np.nan]*3; c1=np.polyfit(1/Mu[-2:],Au[-2:],1)
    return up,float(c2[2]),float(c1[1])
for st in steps:
    rec_pt=st.endswith('*'); sg,N=st.rstrip('*').split(':'); sg=float(sg.rstrip('*')); N=int(N)
    t0=time.time(); br=Br(N,a,sg); b=rn.resize(b,br.K)
    bf,af,nf,inf,ok=fold(br,b,al,float(np.linalg.norm(b))); Ms=br.M(bf)
    jump=Mprev is not None and not (0.5<Ms/Mprev<2)
    r=dict(sigma=sg,N=N,alpha_star=float(af),M_star=Ms,n_star=nf,res=inf['res'],conv=bool(ok),jump=bool(jump),sec=time.time()-t0)
    if rec_pt:
        lam=eig0(br,bf,af); r['lam_min']=lam.real; r['lam_im']=lam.imag
        np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/b_{tag}_s{sg:g}_N{N}.npy"),bf)
        if os.environ.get('FULLEIG')=='1':
            ev=np.linalg.eigvals(br.J(bf,af)); o=np.argsort(-ev.real); r['ev_top3']=[[float(ev[i].real),float(ev[i].imag)] for i in o[:3]]
        if UP:
            up,ai,ai2=upper(br,bf,af,nf,Ms); r.update(upper=up,alpha_inf=ai,alpha_inf_lin2=ai2,window=ai-float(af),window_lin2=ai2-float(af))
    log(json.dumps({k:v for k,v in r.items() if k!='upper'})); out['rows'].append(r); json.dump(out,open(OUT,'w'),indent=1)
    if not jump and np.isfinite(af): b,al,Mprev=bf,af,Ms
    if rec_pt and EDGE:
        # march in a upward from a, adaptive; stop when da<2e-6
        aa,da,bb,ala,nn,Mp=a,5e-4,bf,af,nf,Ms; E=[dict(a=aa,alpha=float(af),M=Ms,res=inf['res'],conv=True)]
        while da>=2e-6 and aa<1.70:
            at=round(aa+da,7); brE=Br(N,at,sg)
            try: b2,a2,n2,i2,ok2=fold(brE,bb,ala,nn); M2=brE.M(b2)
            except Exception as ex: ok2=False; a2=np.nan; M2=np.nan; i2=dict(res=np.inf)
            good=bool(ok2 and i2['res']<1e-8 and np.isfinite(a2) and a2>-50 and 0.67<M2/Mp<1.5 and abs(a2-ala)<0.1)
            e=dict(a=at,alpha=float(a2),M=float(M2),res=float(i2['res']),conv=good); E.append(e); log('  edge '+json.dumps(e))
            if good: aa,bb,ala,nn,Mp=at,b2,a2,n2,M2; da=min(da*1.5,2e-3) if da>=5e-4 else da
            else: da/=4
        out['edge'].append(dict(sigma=sg,N=N,pts=E,a_last=aa)); json.dump(out,open(OUT,'w'),indent=1)
        np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/b_{tag}_edge_s{sg:g}_N{N}.npy"),bb)
log('done')
