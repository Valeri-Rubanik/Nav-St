"""usage: fold_hom.py tag N mode p1,p2,...   fold alpha* at a=0.5 along a kernel homotopy, start: base fold (audit r9)."""
import os as _os
import numpy as np, sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/T17")); import t17lib as T, r3_newton as rn
tag,N,mode=sys.argv[1],int(sys.argv[2]),sys.argv[3]; PS=[float(x) for x in sys.argv[4].split(',')]
br=T.make_br(N,0.5); import os
b=rn.resize(np.load(os.environ.get('START',_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r9_b_repro_fold_a0.5_N{N}_fold.npy"))),br.K); n=float(np.linalg.norm(b)); al=float(os.environ.get('AL0','3.547'))
out=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',f"v2_numerics/T17/fold_{tag}.json"); R=json.load(open(out))['pts'] if os.environ.get('RESUME') else []
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
for p in PS:
    T.set_kernel(br,mode,p); t0=time.time()
    try: bn,aln,nn,inf,ok=T.afold_alpha(br,b,al,n,0.5)
    except Exception as e: log(f'EXC {p} {e}'); R.append(dict(par=p,error=str(e))); break
    M=br.M(bn); r=dict(par=p,alpha_star=float(aln),M=M,n=float(nn),res=inf['res'],conv=bool(ok),sec=round(time.time()-t0))
    try: lam=T.eig0(br,bn,aln); r['lam0']=[lam.real,lam.imag]
    except Exception as e: r['lam0']=str(e)
    R.append(r); log(json.dumps(r)); json.dump(dict(N=N,mode=mode,a=0.5,sigma=0.03,pts=R),open(out,'w'),indent=1)
    Mprev=R[-2]['M'] if len(R)>1 and 'M' in R[-2] else None
    if ok and inf['res']<1e-8 and np.isfinite(aln) and (Mprev is None or 0.33<M/Mprev<3):
        b,al,n=bn,aln,nn; np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',f"v2_numerics/T17/b_fold_{tag}_{p:.4f}.npy"),bn)
    else: log('guard: not accepted; stop'); break
log('done')
