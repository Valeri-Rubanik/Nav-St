# homotopy g_s=(1-s)*exp(-(k*0.3)^2)+s*delta_{k1}; fixed s list; checkpoint per s. usage: gs_fold.py N s1,s2,...
from kmodel import *
import os
N=int(sys.argv[1]); SS=[float(x) for x in sys.argv[2].split(',')]
br=KBr(N,0.5,0.3); K=br.K; k=br.m.k
g0=np.exp(-(k*0.3)**2); d1=(k==1).astype(float)
ck=f'gs_ck_{N}.json'
fo=json.load(open(f'fold_N{N}.json')); r=[x for x in fo if abs(x['ell']-0.3)<1e-9][0]
C=json.load(open(ck)) if os.path.exists(ck) else [dict(s=0.0,alpha=r['alpha'],n=r['n'],b=f'fold_N{N}_ell0.300.npy',M=r['M'])]
last=C[-1]; state=(np.load(last['b']),last['alpha'],last['n'])
for t in SS:
    if t<=last['s']: continue
    br.m.set_g((1-t)*g0+t*d1); bb,aa,nn=state; t0=time.time()
    try:
        bn,an,nnn,inf,ok=fold_alpha(br,bb,aa,nn,nit=int(os.environ.get('NIT','12')))
        good=ok and inf['res']<1e-8 and 0.5<br.M(bn)/br.M(bb)<2
    except Exception as e: good=False; log(f'exc {e}')
    if not good: log(f's={t}: FAILED ({time.time()-t0:.0f}s)'); break
    state=(bn,an,nnn); fn=f'gs_{N}_s{t:.4f}.npy'; np.save(fn,bn)
    C.append(dict(s=t,alpha=float(an),M=br.M(bn),n=float(nnn),b=fn,res=inf['res'],sec=round(time.time()-t0))); json.dump(C,open(ck,'w'),indent=1); log(C[-1])
