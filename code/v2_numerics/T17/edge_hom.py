"""usage: edge_hom.py tag N mode p1,p2,...  edge a_e = max_alpha a_fold(alpha) along a kernel homotopy (p=1, sigma=0.03).
Start: base edge profile v2_numerics/b_ed_c03_2048_0.7778.npy (resized to N), alpha_e0=0.77607, a0=1.6378."""
import os as _os
import numpy as np, sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/T17")); import t17lib as T, r3_newton as rn
tag,N,mode=sys.argv[1],int(sys.argv[2]),sys.argv[3]; PS=[float(x) for x in sys.argv[4].split(',')]
DA=float(__import__('os').environ.get('DA','0.01'))
import os
br=T.make_br(N,1.6378); b=rn.resize(np.load(os.environ.get('START',_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/b_ed_c03_2048_0.7778.npy"))),br.K); n=float(np.linalg.norm(b))
a=float(os.environ.get('A0','1.6378')); alc=float(os.environ.get('ALC','0.77607')); out=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',f"v2_numerics/T17/edge_{tag}.json"); R=json.load(open(out))['pts'] if os.environ.get('RESUME') else []
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
def pt(al,b,a,n):
    bn,an,nn,inf,ok=T.afold(br,b,al,a,n); return dict(alpha=al,a_fold=float(an),n=float(nn),M=br.M(bn),res=inf['res'],conv=bool(ok)),bn
for p in PS:
    T.set_kernel(br,mode,p); t0=time.time(); P=[]; B={}
    try:
        bs,as_,ns=b,a,n
        for rc in range(4):
            P=[]; B={}
            for al in (alc, alc-DA, alc+DA):
                r,bn=pt(al,bs,as_,ns); P.append(r); B[al]=bn
                if not (r['conv'] and r['res']<1e-8): raise RuntimeError(f'afold not converged at alpha={al}: {r}')
            x=np.array([q['alpha'] for q in P]); y=np.array([q['a_fold'] for q in P]); c=np.polyfit(x-alc,y,2)
            if c[0]>=0: raise RuntimeError(f'no maximum: curvature {c[0]}')
            alm=alc-c[1]/(2*c[0])
            if abs(alm-alc)<=1.5*DA: break
            log(f'recenter {alc} -> {alm}'); step=np.clip(alm-alc,-3*DA,3*DA); j=int(np.argmax([q['a_fold'] for q in P])); 
            bs,as_,ns=B[P[j]['alpha']],P[j]['a_fold'],P[j]['n']; alc=float(alc+step)
        else: raise RuntimeError(f'max not bracketed after recentering: {alm}')
        r,bn=pt(alm,B[alc],P[0]['a_fold'],P[0]['n']); P.append(r); B[alm]=bn
        x=np.array([q['alpha'] for q in P]); y=np.array([q['a_fold'] for q in P]); c=np.polyfit(x-alm,y,2)
        ale=alm-c[1]/(2*c[0]); ae=float(np.polyval(c,ale-alm)); curv=float(c[0])
        D=T.disc(br,bn,alm,r['a_fold'])
        rec=dict(par=p,a_e=ae,alpha_e=float(ale),a_fold_at_alm=r['a_fold'],alm=float(alm),curv=curv,M=r['M'],n=r['n'],pts=P,disc=D,sec=round(time.time()-t0))
    except Exception as e:
        rec=dict(par=p,error=str(e),pts=P,sec=round(time.time()-t0)); R.append(rec); log(json.dumps(rec)); json.dump(dict(N=N,mode=mode,pts=R),open(out,'w'),indent=1); log('stop'); break
    R.append(rec); log(json.dumps({k:v for k,v in rec.items() if k!='pts'})); json.dump(dict(N=N,mode=mode,sigma=0.03,pts=R),open(out,'w'),indent=1)
    Mp=R[-2]['M'] if len(R)>1 and 'M' in R[-2] else None
    if Mp is not None and not (0.33<rec['M']/Mp<3): log('guard M jump; stop'); break
    b,a,n,alc=bn,r['a_fold'],r['n'],float(ale); np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',f"v2_numerics/T17/b_edge_{tag}_{p:.4f}.npy"),bn)
log('done')
