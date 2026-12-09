import os as _os
# fold alpha*(a=0.5) vs S, continuation from S=inf. usage: sat_fold.py N kern   (kern: H | 0.1 | first). checkpoint sf_<N>_<kern>.json
from satmodel import *
N=int(sys.argv[1]); kern=sys.argv[2]
SS=[1e6,1e5,3e4,1e4,5e3,3e3,2e3,1500,1e3,800,600,500,400,300,200,150,100,70,50]
ck=f'sf_{N}_{kern}.json'
br=SBr(N,0.5,kern,None); K=br.K
KD=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"NavSt_neural/kernel")
if os.path.exists(ck): C=json.load(open(ck))
else:
    if kern=='H':
        tag=f'a0.5_N{N}_pad4'; b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy")),K); al=json.load(open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_{tag}.json")))['fold']['alpha_star']
    elif kern=='first':
        r=[x for x in json.load(open(f'{KD}/ff_ck_{N}.json')) if x['s']==1.0][0]; b=np.load(f"{KD}/{r['b']}"); al=r['alpha']
    else:
        r=[x for x in json.load(open(f'{KD}/fold_N{N}.json')) if abs(x['ell']-float(kern))<1e-9][0]; b=np.load(f"{KD}/fold_N{N}_ell{float(kern):.3f}.npy"); al=r['alpha']
    bn,an,nn,inf,ok=fold_alpha(br,b*0.99,al*1.0002,float(np.linalg.norm(b))*0.99)
    fn=f'sfb_{N}_{kern}_Sinf.npy'; np.save(fn,bn)
    C=[dict(S=None,alpha=float(an),M=br.M(bn),n=float(nn),b=fn,ok=bool(ok),res=inf['res'])]; json.dump(C,open(ck,'w'),indent=1); log(C[-1])
last=C[-1]
for S in SS:
    if last['S'] is not None and S>=last['S']: continue
    br.m.S=S; b=np.load(last['b']); t0=time.time()
    try:
        bn,an,nn,inf,ok=fold_alpha(br,b,last['alpha'],last['n'],nit=25); good=ok and inf['res']<1e-8 and 0.6<br.M(bn)/last['M']<1.6
    except Exception as e: good=False; log(f'exc {e}')
    if not good:
        log(f'S={S}: fold continuation FAILED (ok={ok if "ok" in dir() else None}) {time.time()-t0:.0f}s'); C.append(dict(S=S,failed=True)); json.dump(C,open(ck,'w'),indent=1); break
    fn=f'sfb_{N}_{kern}_S{S:g}.npy'; np.save(fn,bn)
    last=dict(S=S,alpha=float(an),M=br.M(bn),n=float(nn),b=fn,ok=True,res=inf['res'],sec=round(time.time()-t0)); C.append(last); json.dump(C,open(ck,'w'),indent=1); log(last)
