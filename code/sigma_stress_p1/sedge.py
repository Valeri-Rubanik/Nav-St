"""edge march in a of the upper SN fold at fixed sigma, guarded secant (aborts early when M leaves [0.67,1.5]*Mprev or alpha jumps).
usage: sedge.py tag sigma N start_npy start_alpha a_start [da0]"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,sg,N,snpy,sal,a0=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]),float(sys.argv[6]); da=float(sys.argv[7]) if len(sys.argv)>7 else 1e-3
def gfold(br,b,al,n,Mp,alp):
    def bad(bb,aa): M=br.M(bb); return not(np.isfinite(aa) and 0.67<M/Mp<1.5 and abs(aa-alp)<0.15)
    b,al,i0=br.solve(b,al,n)
    if bad(b,al): return None
    n1=n*1.02; b1,al1,i1=br.solve(b.copy()*n1/n,al,n1); H=[(n,i0['dadn'],b,al),(n1,i1['dadn'],b1,al1)]
    for it in range(25):
        (na,ga,_,_),(nb,gb,bb,ab)=H[-2],H[-1]; nn=nb-gb*(nb-na)/(gb-ga); nn=min(max(nn,nb*0.6),nb*1.6)
        bn,an,inf=br.solve(bb*nn/np.linalg.norm(bb),ab,nn); H.append((nn,inf['dadn'],bn,an))
        if bad(bn,an) or inf['res']>1e-6: return None
        if abs(nn-nb)<1e-10*nn: return bn,an,nn,inf
    return None
br=Br(N,a0,sg); b=rn.resize(np.load(snpy),br.K); n=float(np.linalg.norm(b))
from sbr import fold
b,al,n,inf,ok=fold(br,b,sal,n); Mp=br.M(b); log(f'start a={a0} alpha*={al:.10f} M*={Mp:.2f} conv={ok} res={inf["res"]:.1e}')
E=[dict(a=a0,alpha=float(al),M=Mp,res=inf['res'],conv=bool(ok))]; aa=a0; OUT=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/se_{tag}.json")
while da>=2e-6 and aa<1.9:
    at=round(aa+da,8); brE=Br(N,at,sg); r=gfold(brE,b,al,n,Mp,al)
    good=r is not None and r[3]['res']<1e-8
    if good: b2,a2,n2,i2=r; M2=brE.M(b2); e=dict(a=at,alpha=float(a2),M=M2,res=i2['res'],conv=True); aa,b,al,n,Mp=at,b2,a2,n2,M2; np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"sigma_stress_p1/b_se_{tag}_last.npy"),b)
    else: e=dict(a=at,conv=False); da/=4
    E.append(e); log(json.dumps(e)); json.dump(dict(sigma=sg,N=N,pts=E,a_last=aa),open(OUT,'w'),indent=1)
log(f'a_last={aa} done')
