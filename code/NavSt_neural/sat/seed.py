import os as _os
from satmodel import *
N=int(sys.argv[1]); kern=sys.argv[2]; KD=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"NavSt_neural/kernel")
br=SBr(N,0.5,kern,None); K=br.K
if kern=='H':
    tag=f'a0.5_N{N}_pad4'; b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy")),K); al=json.load(open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_{tag}.json")))['fold']['alpha_star']
elif kern=='first':
    r=[x for x in json.load(open(f'{KD}/ff_ck_{N}.json')) if x['s']==1.0][0]; b=np.load(f"{KD}/{r['b']}"); al=r['alpha']
else:
    r=[x for x in json.load(open(f'{KD}/fold_N{N}.json')) if abs(x['ell']-float(kern))<1e-9][0]; b=np.load(f"{KD}/fold_N{N}_ell{float(kern):.3f}.npy"); al=r['alpha']
bn,an,nn,inf,ok=fold_alpha(br,b*0.99,al*1.0002,float(np.linalg.norm(b))*0.99)
fn=f'sfb_{N}_{kern}_Sinf.npy'; np.save(fn,bn)
json.dump([dict(S=None,alpha=float(an),M=br.M(bn),n=float(nn),b=fn,ok=bool(ok),res=inf['res'])],open(f'sf_{N}_{kern}.json','w'),indent=1); log((kern,an,ok))
