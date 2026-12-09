from kmodel import *
N=int(sys.argv[1]); br=KBr(N,0.5,0.3); K=br.K; k=br.m.k
br.set_kernel(0.0,True)
b=np.load(f'first_fold_{N}_s1.00000.npy'); n0=float(np.linalg.norm(b)); a0=float(sys.argv[2])
out=[]
for fac in (0.9,0.95,1.0,1.05,1.1,1.2):
    n=n0*fac; bb,al,inf=br.solve(b*fac,a0,n)
    out.append((fac,float(f"{al:.6f}"),float(f"{inf['dadn']:.2e}"),float(f"{br.M(bb):.1f}")))
log(f'first-mode N={N}: '+str(out))
