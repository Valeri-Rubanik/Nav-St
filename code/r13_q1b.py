import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time
from r10_br import Br, fold; import r3_newton as rn
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
N=int(sys.argv[1]); out=[]
br=Br(N,1.6375); b=rn.resize(np.load('audit/r13_b_fold_a1.6375_N1024.npy'),br.K); al=0.8295143821; n=float(np.linalg.norm(b))
if N!=1024:
    for a in (1.635,1.636,1.637): 
        br=Br(N,a); bb=rn.resize(np.load(f'audit/r13_b_fold_a{a:g}_N1024.npy'),br.K); bf,af,nf,inf,ok=fold(br,bb,0.9,float(np.linalg.norm(bb)))
        r=dict(a=a,N=N,alpha=float(af),M=br.M(bf),res=inf['res'],conv=bool(ok)); out.append(r); log(json.dumps(r))
a=1.6375; da=0.0001
while a<1.6395:
    a=round(a+da,6); br=Br(N,a)
    bf,af,nf,inf,ok=fold(br,b,al,n); conv=bool(ok and inf['res']<1e-8 and af>-50 and br.M(bf)<1e4)
    r=dict(a=a,N=N,alpha=float(af),M=br.M(bf),res=inf['res'],conv=conv); out.append(r); log(json.dumps(r)); json.dump(out,open(f'audit/r13_q1b_N{N}.json','w'),indent=1)
    if not conv:
        if da<2e-6: break
        a=round(a-da,6); da/=4; continue
    b,al,n=bf,af,nf
    # also stationary solve at fixed n slightly off fold: alpha sign check / eigen
