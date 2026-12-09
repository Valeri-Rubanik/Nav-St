import os as _os
# fold alpha*(a=0.5) vs ell, continuation in ell from the ell=0 fold; usage: run_fold.py N
from kmodel import *
N=int(sys.argv[1]); tag=f'a0.5_N{N}_pad4'
jd=json.load(open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_{tag}.json"))); b0=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy")); a0=jd['fold']['alpha_star']
br=KBr(N,0.5,0.0); K=br.K; b=rn.resize(b0,K)
bn,an,nn,inf,ok=fold_alpha(br,b*0.99,a0*1.0005,float(np.linalg.norm(b))*0.99)
res=[dict(ell=0.0,alpha=an,M=br.M(bn),n=float(nn),ok=bool(ok),res=inf['res'])]; log(res[-1])
state=(bn,an,nn); ell=0.0
targets=[0.01,0.02,0.03,0.05,0.07,0.1,0.15,0.2,0.25,0.3,0.4,0.5,0.7,1.0]
for tg in targets:
    # step from ell to tg, halving on failure
    step=tg-ell; cur=ell; stack=[tg]; 
    while stack:
        t=stack[-1]; br.set_kernel(t); bb,aa,nnn=state
        try:
            bn,an,nn,inf,ok=fold_alpha(br,bb,aa,nnn)
            good= ok and inf['res']<1e-8 and 0.7<br.M(bn)/br.M(bb)<1.4
        except Exception as e:
            good=False; ok=False; inf={'res':float('nan')}; log(f'exc {e}')
        if good:
            state=(bn,an,nn); cur=t; stack.pop()
            if not stack or True: pass
        else:
            mid=0.5*(cur+t)
            if abs(t-cur)<1e-4: log(f'FAILED at ell={t} (from {cur})'); stack=None; break
            stack.append(mid)
    if stack is None: break
    ell=cur
    r=dict(ell=ell,alpha=state[1],M=br.M(state[0]),n=float(state[2]),ok=True,res=None); res.append(r); log(r)
    np.save(f'fold_N{N}_ell{ell:.3f}.npy',state[0])
    json.dump(res,open(f'fold_N{N}.json','w'),indent=1)
json.dump(res,open(f'fold_N{N}.json','w'),indent=1)
