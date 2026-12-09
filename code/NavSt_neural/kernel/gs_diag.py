from kmodel import *
N=1024; br=KBr(N,0.5,0.3); K=br.K; k=br.m.k
g0=np.exp(-(k*0.3)**2); d1=(k==1).astype(float)
fo=json.load(open('fold_N1024.json')); r=[x for x in fo if abs(x['ell']-0.3)<1e-9][0]
b=np.load('fold_N1024_ell0.300.npy'); n0=r['n']; a0=r['alpha']
for t in (0.0,0.05,0.1,0.25):
    br.m.set_g((1-t)*g0+t*d1)
    out=[]
    for fac in (0.8,0.9,1.0,1.1,1.2):
        n=n0*fac; bb,al,inf=br.solve(b*fac,a0,n)
        out.append((fac,round(al,5),round(inf['dadn'],4),f"{inf['res']:.1e}"))
    log(f's={t}: '+str(out))
