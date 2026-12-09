"""v2 task 1: exact n-turn (dn/dalpha=0) of the a=1.7, sigma=0.03 loop.
At fixed alpha: Newton F(b,alpha)=0 (analytic J), then exact tangent db/dalpha=-J^{-1}F_alpha, g=dn/dalpha=b.db/dalpha/|b|.
Root of g by safeguarded secant (= arc step -> 0). Fixed-alpha continuation uses the tangent predictor and small alpha steps.
usage: nturn.py tag N start_npz start_key alpha_start alpha_targets(comma) [refine]"""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, json, sys, time, scipy.linalg as sl
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..')); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..','sigma_stress_p1'))
import r3_newton as rn
from sbr import Br
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
tag,N,npz,key,a0=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4],float(sys.argv[5])
targets=[float(x) for x in sys.argv[6].split(',')] if len(sys.argv)>6 and sys.argv[6] else []
br=Br(N,1.7,0.03); K=br.K
b=rn.resize(np.load(npz)[key] if npz.endswith('.npz') else np.load(npz),K)
OUT=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"v2_numerics/nt_{tag}.json"); R=[]
def ev(b,al):
    for it in range(20):
        J=br.J(b,al); f=br.F(b,al); lu=sl.lu_factor(J,check_finite=False); d=sl.lu_solve(lu,-f,check_finite=False)
        if np.linalg.norm(d)>0.05*np.linalg.norm(b): d*=0.05*np.linalg.norm(b)/np.linalg.norm(d)
        b=b+d
        if np.linalg.norm(d)/np.linalg.norm(b)<1e-12: break
    J=br.J(b,al); lu=sl.lu_factor(J,check_finite=False)
    db=sl.lu_solve(lu,-br.Fa(b),check_finite=False); n=float(np.linalg.norm(b)); g=float(b@db/n)
    br.m.alpha=al; res=br.m.fullres(b)/br.M(b); a=np.abs(b)
    r=dict(alpha=float(al),n=n,M=br.M(b),g=g,res=float(res),it=it,tail10=float(a[int(0.9*K):].max()/a.max()))
    R.append(r); json.dump(R,open(OUT,'w'),indent=1); log(json.dumps(r)); return b,db,r
b,db,r=ev(b,a0); al=a0
# continuation to targets with tangent predictor, max step 0.005 in alpha
for tg in targets:
    while abs(tg-al)>1e-12:
        h=np.clip(tg-al,-0.005,0.005); bp=b+h*db
        b2,db2,r2=ev(bp,al+h)
        if abs(r2['n']-r['n'])>0.02*r['n'] or r2['res']>1e-8: log('JUMP/FAIL guard -> stop'); sys.exit(1)
        b,db,r,al=b2,db2,r2,al+h
# secant refine on g between last two points if sign change present
G=[x for x in R]; G.sort(key=lambda x:x['alpha'])
br_=[(G[i],G[i+1]) for i in range(len(G)-1) if G[i]['g']*G[i+1]['g']<0]
log(f'sign changes: {[(p["alpha"],q["alpha"]) for p,q in br_]}')
if br_:
    p,q=br_[0]; ap,gp,aq,gq=p['alpha'],p['g'],q['alpha'],q['g']
    # restart from b at nearer point
    for it in range(12):
        am=aq-gq*(aq-ap)/(gq-gp)
        bb,dbb,rm=ev(b+(am-al)*db,am); b,db,al=bb,dbb,am
        if rm['g']*gp<0: aq,gq=am,rm['g']
        else: ap,gp=am,rm['g']
        if abs(aq-ap)<2e-8 or abs(rm['g'])<1e-9: break
    log(f'RESULT N={N} alpha_turn={am:.8f} n={rm["n"]:.8f} M={rm["M"]:.6f} bracket=[{min(ap,aq):.8f},{max(ap,aq):.8f}]')
    np.save(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"v2_numerics/b_nt_{tag}.npy"),b)
log('done')
