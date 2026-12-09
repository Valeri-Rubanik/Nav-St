# alpha(n) along the branch through the fold, fixed-norm Newton (br.solve), continuation in n from the S=inf fold state.
# usage: sat_scan.py N kern S   (S float or inf). checkpoint: sc_<N>_<kern>_S<S>.json (one entry per n point; restart continues)
from satmodel import *
N=int(sys.argv[1]); kern=sys.argv[2]; Ss=sys.argv[3]; S=None if Ss=='inf' else float(Ss)
br=SBr(N,0.5,kern,S); K=br.K
ck=f'sc_{N}_{kern}_S{Ss}.json'
C0=json.load(open(f'sf_{N}_{kern}.json'))[0]; b0=np.load(C0['b']); al0=C0['alpha']; n0=C0['n']
up=[n0*r for r in np.r_[1.0,1.03,1.07,1.12,1.2,1.35,1.5,1.75,2.0,2.5,3.0,4.0,5.0,6.5,8.0,10.0]]
dn=[n0*r for r in (0.97,0.93,0.88,0.8,0.7,0.6,0.5,0.4,0.3)]
P=json.load(open(ck)) if os.path.exists(ck) else []
done={round(p['n'],6) for p in P}
def run(seq,b,al):
    for n in seq:
        if round(n,6) in done:
            p=[q for q in P if round(q['n'],6)==round(n,6)][0]
            if p.get('fail'): return
            b=np.load(p['b']); al=p['alpha']; continue
        t0=time.time()
        try: bn,an,inf=br.solve(b*n/np.linalg.norm(b),al,n)
        except Exception as e: log(f'exc {e}'); inf={'res':1}; an=np.nan
        if not (inf['res']<1e-8):
            P.append(dict(n=n,fail=True,res=inf['res'])); json.dump(P,open(ck,'w'),indent=1); log(f'n={n:.2f} FAIL res={inf["res"]:.1e}'); return
        ev=eig_max(br,bn,an); fn=f'scb_{N}_{kern}_S{Ss}_n{n:.3f}.npy'; np.save(fn,bn)
        oh=br.m.b2oh(bn); tail=float(np.abs(bn[-K//4:]).max()/np.abs(bn).max())
        p=dict(n=n,alpha=float(an),M=br.M(bn),dadn=inf['dadn'],res=inf['res'],lam_max=[ev.real,ev.imag],spec_tail=tail,b=fn,sec=round(time.time()-t0))
        P.append(p); json.dump(P,open(ck,'w'),indent=1); log({k:v for k,v in p.items() if k!='b'}); b,al=bn,an
run(up,b0,al0); run(dn,b0,al0)
log('done')
