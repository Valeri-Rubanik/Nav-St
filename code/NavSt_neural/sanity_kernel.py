import os as _os
# Quick sanity estimate (read-only use of Грогби's saved states): how much of the
# nonlocal term H(w) at the edge-fold states lives at high wavenumbers, i.e. how much
# a finite-range odd neural kernel with symbol -i sgn(k) exp(-(k*l)^2) would change it.
import numpy as np, glob, json
fs=sorted(glob.glob(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',"v2_numerics/b_ed_c03_2048_*.npy")))
out={}
for f in fs:
    b=np.load(f); b=np.ravel(b); K=len(b); k=np.arange(1,K+1)
    E=np.sum(b**2)
    row={'K':K,'M_proxy_sum|b|':float(np.abs(b).sum())}
    for l in [0.01,0.03,0.1,0.3,1.0]:
        g=np.exp(-(k*l)**2)
        row[f'l={l}']=float(np.sqrt(np.sum(((1-g)*b)**2)/E))
    # spectral centroid
    row['k_rms']=float(np.sqrt(np.sum(k**2*b**2)/E))
    out[f.split('/')[-1]]=row
for n,r in out.items(): print(n,{a:(round(v,5) if isinstance(v,float) else v) for a,v in r.items()})
json.dump(out,open('sanity_kernel.json','w'),indent=1)
