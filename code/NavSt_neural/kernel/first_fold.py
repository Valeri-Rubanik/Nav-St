# first-mode-only kernel g=delta_{k1}: homotopy g_s=(1-s)*exp(-(k*0.3)^2)+s*delta_{k1}; fold alpha*(a=0.5), N=1024. checkpoints ff_ck.json
from kmodel import *
import os
N=int(sys.argv[1]); br=KBr(N,0.5,0.3); K=br.K; k=br.m.k
g0=np.exp(-(k*0.3)**2); d1=(k==1).astype(float)
ck=f'ff_ck_{N}.json'
fo=json.load(open(f'fold_N{N}.json')); r=[x for x in fo if abs(x['ell']-0.3)<1e-9][0]
if os.path.exists(ck): C=json.load(open(ck))
else: C=[dict(s=0.0,alpha=r['alpha'],n=r['n'],b=f'fold_N{N}_ell0.300.npy')]
last=C[-1]; s=last['s']; state=(np.load(last['b']),last['alpha'],last['n'])
stack=[1.0]
while stack:
    t=stack[-1]; br.m.set_g((1-t)*g0+t*d1); bb,aa,nn=state
    try:
        bn,an,nnn,inf,ok=fold_alpha(br,bb,aa,nn); good=ok and inf['res']<1e-8 and 0.5<br.M(bn)/br.M(bb)<2
    except Exception as e: good=False; log(f'exc {e}')
    if good:
        state=(bn,an,nnn); s=t; stack.pop(); fn=f'first_fold_{N}_s{t:.5f}.npy'; np.save(fn,bn)
        C.append(dict(s=t,alpha=float(an),M=br.M(bn),n=float(nnn),b=fn,res=inf['res'])); json.dump(C,open(ck,'w'),indent=1); log(C[-1])
    else:
        if abs(t-s)<1e-4: log(f'FAILED between s={s} and {t}'); break
        stack.append(0.5*(s+t))
