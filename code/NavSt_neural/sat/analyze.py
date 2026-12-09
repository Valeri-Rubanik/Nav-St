import json,glob,re
rows=[]
for f in sorted(glob.glob('sc_*.json')):
    m=re.match(r'sc_(\d+)_(.+)_S(.+)\.json',f); N,k,S=m.groups()
    P=json.load(open(f)); fails=sum(1 for p in P if p.get('fail')); P=[p for p in P if not p.get('fail')]; P.sort(key=lambda p:p['n'])
    al=[p['alpha'] for p in P]; lam=[p['lam_max'][0] for p in P]
    ext=[(round(P[i]['M'],1),round(al[i],8),'min' if al[i]<al[i-1] else 'max') for i in range(1,len(P)-1) if (al[i]-al[i-1])*(al[i+1]-al[i])<0]
    nst=sum(1 for l in lam if l<0)
    print(f"N={N} {k:5} S={S:5}: pts={len(P):2} fails={fails} M=[{P[0]['M']:.0f},{P[-1]['M']:.0f}] alpha=[{min(al):.7f},{max(al):.7f}] extrema={ext} stable={nst}/{len(P)} maxtail={max(p['spec_tail'] for p in P):.1e}")
