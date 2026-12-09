import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys
from r10_br import Br, fold; import r3_newton as rn
a=float(sys.argv[1]); f=sys.argv[2]; al=float(sys.argv[3]); out=[]
b0=np.load(f)
for N in (1024,2048,4096):
    br=Br(N,a); b=rn.resize(b0,br.K); bf,af,nf,inf,ok=fold(br,b,al,float(np.linalg.norm(b)))
    r=dict(a=a,N=N,alpha=float(af),M=br.M(bf),res=inf['res'],conv=bool(ok)); out.append(r); print(r,flush=True); b0=rn.resize(bf,Br(1024,a).K) if False else b0
v=[r['alpha'] for r in out]; print('rich',v[2]+(v[2]-v[1])/3,(v[0]-v[1])/(v[1]-v[2]))
json.dump(out,open(f'audit/r13_amin_a{a:g}.json','w'),indent=1)
