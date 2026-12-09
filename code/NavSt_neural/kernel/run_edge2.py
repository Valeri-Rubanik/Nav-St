import os as _os
# edge a_e(ell): for each ell, a_fold(alpha) at several alpha, parabola fit for max; then disc AC-B^2 at the edge. usage: run_edge.py N [first]
from kmodel import *
N=int(sys.argv[1]); first=len(sys.argv)>2
br=KBr(N,1.6378,0.0); K=br.K
b=rn.resize(np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"v2_numerics/b_ed_c03_2048_0.7778.npy")),K); n=float(np.linalg.norm(b)); al0=0.7778; a=1.63787
bn,an,nn,inf,ok=fold_a(br,b,al0,a,n); assert ok
state=(bn,an,nn); alc=al0
def afold_at(al,st):
    bb,aa,nnn=st; bn,an,nn,inf,ok=fold_a(br,bb,al,aa,nnn)
    good=ok and inf['res']<1e-8 and 0.8<br.M(bn)/br.M(bb)<1.25
    return (bn,an,nn),good
def edge_at_ell(st,alc,dal=0.01):
    """hill-climb: a_fold(alpha) is smooth with a max; parabola through 3 points, iterate; keep states"""
    pts={}
    def ev(al,s0):
        s,g=afold_at(al,s0)
        if g: pts[round(al,6)]=(s[1],s)
        return s,g,
    s0,g=afold_at(alc,st)
    if not g: return None
    pts[round(alc,6)]=(s0[1],s0); cur=alc; d=dal
    for it in range(8):
        ss={}
        for al in (cur-d,cur+d):
            s,g=afold_at(al,pts[round(cur,6)][1]); 
            if not g: return None if it==0 and False else ('fail',al,pts)
            pts[round(al,6)]=(s[1],s)
        a1,a2,a3=pts[round(cur-d,6)][0],pts[round(cur,6)][0],pts[round(cur+d,6)][0]
        den=(a1-2*a2+a3)
        if den>=0: # not a max: move toward larger
            cur = cur+d if a3>a1 else cur-d; continue
        off=0.5*(a1-a3)/den*d   # vertex offset from cur
        new=cur+off
        if abs(off)<0.02*d and it>0: cur=new; break
        s,g=afold_at(new,pts[round(cur,6)][1])
        if not g: return ('fail',new,pts)
        pts[round(new,6)]=(s[1],s); cur=new; d=max(min(d,abs(off)*2),0.0005) if abs(off)<d else d
    return cur,pts
out=[]
def finish(ell,cur,pts):
    # refine: fit parabola to 3 closest points around the best
    keys=sorted(pts); best=max(keys,key=lambda k:pts[k][0]); i=keys.index(best)
    sel=keys[max(0,i-1):i+2]
    if len(sel)<3: sel=sorted(keys,key=lambda k:abs(k-best))[:3]
    x=np.array(sel); y=np.array([pts[k][0] for k in sel]); c=np.polyfit(x,y,2); ae_al=-c[1]/(2*c[0]); ae=np.polyval(c,ae_al)
    return float(ae_al),float(ae),best,pts[best][1]
ells=[('G',0.0)]+[('G',e) for e in (0.01,0.03,0.05,0.07,0.1,0.15,0.2,0.3,0.5,0.7,1.0)] if not first else [('F',0)]
import os
if os.environ.get('ELLS') and not first: ells=[('G',float(x)) for x in os.environ['ELLS'].split(',')]
st=state
for kind,ell in ells:
    if kind=='G': br.set_kernel(ell)
    else:
        br.set_kernel(0.0,True)
    r=edge_at_ell(st,alc)
    if r is None or r[0]=='fail': log(f'ell={ell}: edge search FAILED {r[:2] if r else r}'); out.append(dict(ell=ell,first=first,failed=True)); json.dump(out,open(f'edge_N{N}{"_first" if first else ""}.json','w'),indent=1); break
    cur,pts=r; ae_al,ae,best,sb=finish(ell,cur,pts)
    # discriminant at the fold closest to the edge
    d=disc(br,sb[0],best,sb[1])
    rec=dict(ell=ell,first=first,alpha_e=ae_al,a_e=ae,alpha_best=best,a_fold_best=float(sb[1]),M=br.M(sb[0]),npts=len(pts),pts={str(k):v[0] for k,v in sorted(pts.items())},**d)
    out.append(rec); log({k:v for k,v in rec.items() if k!='pts'})
    st=sb if False else (pts[best][1]); alc=best
    json.dump(out,open(f'edge_N{N}{"_first" if first else ""}.json','w'),indent=1)
