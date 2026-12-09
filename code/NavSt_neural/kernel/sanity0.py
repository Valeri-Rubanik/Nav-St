import os as _os
# ell=0 must reproduce original: (i) fold alpha*(a=0.5) N=1024 vs audit json, (ii) edge fold a at alpha=0.7778, N=2048 vs ed_c03_2048.json
from kmodel import *
for N in (1024,):
    tag=f'a0.5_N{N}_pad4'; jd=json.load(open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_{tag}.json"))); b0=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy")); a0=jd['fold']['alpha_star']
    br=KBr(N,0.5,0.0); b=rn.resize(b0,br.K); t=time.time()
    bn,an,nn,inf,ok=fold_alpha(br,b*0.99,a0*1.0005,float(np.linalg.norm(b))*0.99)
    log(f'N={N} ell=0 fold alpha*={an:.10f} (audit {a0:.10f}) M={br.M(bn):.3f} (audit {jd["fold"]["M_star"]:.3f}) ok={ok} res={inf["res"]:.1e} {time.time()-t:.0f}s')
N=2048; br=KBr(N,1.6378,0.0); b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/b_ed_c03_2048_0.7778.npy")),br.K); n=float(np.linalg.norm(b))
t=time.time(); bn,an,nn,inf,ok=fold_a(br,b,0.7778,1.63787,n); log(f'N=2048 ell=0 a_fold(alpha=0.7778)={an:.10f} (Грогби 1.6378750102) ok={ok} {time.time()-t:.0f}s')
