"""Computation 1, edge a_e(ell) with checkpoints after every a-fold and restart from saved checkpoints.
Fewer evaluations: start at alpha*, compute alpha*+h, alpha*+2h, vertex of parabola, one more point, 4-point quadratic fit.
usage: edge_ck.py N TAG  (TAG=ell value like 0.03, or 'first' for first-mode kernel)
Reads start from ck_/seed; writes ck_<N>_<tag>.json and edgeck_<N>.json"""
import os as _os
from kmodel import *
N=int(sys.argv[1]); TAG=sys.argv[2]
br=KBr(N,1.6378,0.0); K=br.K
if TAG=='first': br.set_kernel(0.0,True)
else: br.set_kernel(float(TAG))
ck=f'ck_{N}_{TAG}.json'
def save(P): json.dump({str(k):dict(a=v[0],b=v[1].tolist(),n=v[2]) for k,v in P.items()},open(ck,'w'))
def load():
    d=json.load(open(ck)); return {float(k):(v['a'],np.array(v['b']),v['n']) for k,v in d.items()}
def seed():
    if TAG=='first':
        if os.path.exists(f'edgeck_{N}.json'):
            E=json.load(open(f'edgeck_{N}.json')); prev=[e for e in E if e.get('first') is False]
            if prev and os.environ.get('SEEDFROM'):
                e=[x for x in prev if abs(x['ell']-float(os.environ['SEEDFROM']))<1e-9][0]; return e['alpha_best'],(float(e['a_fold_best']),np.load(e['b_best']),e['n_best'])
        raise SystemExit('no seed for first')
    if os.path.exists(f'edgeck_{N}.json'):
        E=json.load(open(f'edgeck_{N}.json'))
        prev=[e for e in E if e.get('first') is False and e['ell']<float(TAG)]
        if prev:
            e=prev[-1]; return e['alpha_best'],(float(e['a_fold_best']),np.load(e['b_best']),e['n_best'])
    b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/b_ed_c03_2048_0.7778.npy")),K)
    return 0.7778,(1.63787,b,float(np.linalg.norm(b)))
import os
P=load() if os.path.exists(ck) else {}
def afold(al,st=None):
    al=round(float(al),6)
    if al in P: return P[al]
    if st is None:
        k=min(P,key=lambda x:abs(x-al)) if P else None
        st=P[k] if k is not None else seed()[1]
    bb,aa,nn=st[1],st[0],st[2]
    t=time.time(); bn,an,nnn,inf,ok=fold_a(br,bb,al,aa,nn)
    good=ok and inf['res']<1e-8
    log(f'N={N} {TAG} alpha={al:.6f} a_fold={an:.9f} ok={ok} res={inf["res"]:.1e} M={br.M(bn):.3f} {time.time()-t:.0f}s')
    if not good: return None
    P[al]=(float(an),bn,float(nnn)); save(P); return P[al]
if not P:
    al0,s=seed(); P[round(al0,6)]=(s[0],s[1],s[2])
    bn,an,nnn,inf,ok=fold_a(br,s[1],al0,s[0],s[2]); P[round(al0,6)]=(float(an),bn,float(nnn)); save(P)
h=float(os.environ.get('H','0.008'))
for it in range(6):
    c=max(P,key=lambda x:P[x][0])
    r1=afold(c-h); r2=afold(c+h)
    if r1 is None or r2 is None: log('fail side'); break
    a1,a2,a3=r1[0],P[c][0],r2[0]; den=a1-2*a2+a3
    if den>=0: log('no max: shift c'); 
    off=0.5*(a1-a3)/den*h if den!=0 else 0.0
    new=round(c+off,6)
    r=afold(new)
    P_=sorted(P,key=lambda x:abs(x-new))[:5]
    x=np.array(P_); y=np.array([P[k][0] for k in P_])
    q=np.polyfit(x,y,2) if len(x)<=4 else np.polyfit(x,y,3)
    # vertex of quadratic part
    if len(x)<=4: vtx=-q[1]/(2*q[0])
    else:
        qq=np.polyfit(x,y,2); vtx=-qq[1]/(2*qq[0])
    log(f'iter {it}: c={c} off={off:.6f} vtx4/quad={vtx:.6f} h={h}')
    if abs(off)<0.05*h or abs(vtx-new)<1e-5: break
    h=min(h,max(abs(off)*1.5,0.002))
c=max(P,key=lambda x:P[x][0])
sel=sorted(P,key=lambda x:abs(x-c))[:5]; x=np.array(sel); y=np.array([P[k][0] for k in sel])
q2=np.polyfit(x,y,2); q3=np.polyfit(x,y,3)
al2=-q2[1]/(2*q2[0]); ae2=np.polyval(q2,al2)
# vertex of cubic: solve derivative 3a x^2+2b x +c =0
A3,B3,C3=q3[:3]; rr=np.roots([3*A3,2*B3,C3]); rr=[z.real for z in rr if abs(z.imag)<1e-12 and abs(z.real-c)<0.05]
al3=rr[0] if rr else al2; ae3=np.polyval(q3,al3)
st=P[c]
d=disc(br,st[1],c,st[0])
np.save(f'edge_best_{N}_{TAG}.npy',st[1])
rec=dict(N=N,tag=TAG,first=(TAG=='first'),ell=None if TAG=='first' else float(TAG),alpha_e=float(al2),a_e=float(ae2),a_e_cubic=float(ae3),alpha_best=float(c),a_fold_best=float(st[0]),n_best=float(st[2]),b_best=f'edge_best_{N}_{TAG}.npy',npts=len(P),pts={str(k):P[k][0] for k in sorted(P)},**d)
log({k:v for k,v in rec.items() if k not in('pts',)})
out=f'edgeck_{N}.json'; E=json.load(open(out)) if os.path.exists(out) else []
E=[e for e in E if e['tag']!=TAG]+[rec]; E.sort(key=lambda e:(e['first'],e['ell'] or 0))
json.dump(E,open(out,'w'),indent=1)
