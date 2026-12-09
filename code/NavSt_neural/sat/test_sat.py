import os as _os
from satmodel import *
N=1024; tag=f'a0.5_N{N}_pad4'; b0=np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../data',"audit",f"r3ca_fold_b_{tag}.npy"))
br=SBr(N,0.5,'H',None); b=rn.resize(b0,br.K)
# jvp check vs finite difference at S=300
br.m.S=300.0; br.m.alpha=3.5; m=br.m
J=br.J(b,3.5); v=np.random.default_rng(1).standard_normal(br.K); h=1e-6*np.linalg.norm(b)
fd=(br.F(b+h*v,3.5)-br.F(b-h*v,3.5))/(2*h)
print('jvp rel err', np.linalg.norm(J@v-fd)/np.linalg.norm(fd))
br.m.S=None; print('S=None F diff vs LinModel', np.abs(br.F(b,3.5)-L.LinModel(N,4,0.03,nu0=1e-3,alpha=3.5,a=0.5,crit=10.0,delta=2.0,P=1.0).Fred(b[None])[0]).max())
