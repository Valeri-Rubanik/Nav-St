import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time
from r10_br import Br, fold; import r3_newton as rn
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
N=int(sys.argv[1]); out={'fold':[],'low':[]}
# (a) fold continuation in a with fine step
br=Br(1024,1.635); b=rn.resize(np.load('audit/r10_b_big3_a1.635_N1024_fold.npy'),Br(N,1.635).K); al=0.9245453039; n=float(np.linalg.norm(b))
for a in [1.635,1.636,1.637,1.6375,1.638,1.6385,1.639,1.6395,1.64]:
    br=Br(N,a)
    try:
        bf,af,nf,inf,ok=fold(br,b,al,n); rec=dict(a=a,N=N,alpha=float(af),M=br.M(bf),res=inf['res'],conv=bool(ok and inf['res']<1e-8))
    except Exception as ex: rec=dict(a=a,N=N,failed=str(ex)); ok=False
    log(json.dumps(rec)); out['fold'].append(rec); json.dump(out,open(f'audit/r13_q1a_N{N}.json','w'),indent=1)
    if not rec.get('conv'): break
    b,al,n=bf,af,nf; np.save(f'audit/r13_b_fold_a{a:g}_N{N}.npy',bf)
# (b) low-M profiles at a=1.64,1.7 (for arclength)
if N==1024:
    br=Br(N,1.635); b=rn.resize(np.load('audit/r10_b_big3_a1.635_N1024_fold.npy'),br.K); al=0.9245453039; n=np.linalg.norm(b)
    while br.M(b)>12.5:
        n*=np.exp(-0.02); b2,a2,ii=br.solve(b*n/np.linalg.norm(b),al,n); b,al=b2,a2
    a=1.635
    for at in (1.64,1.7):
        while a<at-1e-12:
            a=round(a+0.0025,5); B=Br(N,a); b,al,ii=B.solve(b,al,n)
        np.save(f'audit/r13_b_low_a{at:g}_N{N}.npy',b); out['low'].append(dict(a=at,alpha=float(al),M=B.M(b))); log(f'low a={at} alpha={al:.6f} M={B.M(b):.2f}')
    json.dump(out,open(f'audit/r13_q1a_N{N}.json','w'),indent=1)
