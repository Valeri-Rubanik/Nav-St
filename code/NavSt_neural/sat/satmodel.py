"""Computation 2 wrapper (NavSt_neural): saturated stretching  u_x*w  ->  u_x * S*tanh(w/S)  (firing-rate-like saturation).
Built on kernel/kmodel.KModel (kernel g(k): Hilbert, Gaussian ell, or first mode). r3_newton.py / r3n3_lin.py / Грогби's files NOT modified.
S=None (or inf) reproduces the unsaturated model exactly."""
import os as _os
import warnings; warnings.filterwarnings('ignore')
import numpy as np, scipy.fft as sf, scipy.linalg as sl, sys, json, time, os
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..',"NavSt_neural/kernel"))
from kmodel import KModel, KBr, rn, L, log, fold_alpha
WORKERS=rn.WORKERS
class SatModel(KModel):
    S=None
    def fsat(self,w):  return w if self.S is None else self.S*np.tanh(w/self.S)
    def dfsat(self,w): return np.ones_like(w) if self.S is None else 1.0/np.cosh(w/self.S)**2
    def Fhat(self, oh):
        N, PAD, NM = self.N, self.PAD, self.NM
        oh = oh*self.mask
        irf = lambda X, n=N: sf.irfft(X, n=n, axis=-1, workers=WORKERS)
        wd = irf(oh); wx = irf(self.ik*oh); H = irf(self.hm*oh); u = irf(-self.invk*oh)
        big = np.zeros(oh.shape[:-1]+(NM//2+1,), complex); big[..., :N//2] = oh[..., :N//2]
        wf = irf(big, NM)*PAD
        B = sf.rfft(np.abs(wf), axis=-1, workers=WORKERS)[..., :N//2+1]/PAD
        aw = irf(B*self.Gh); nu = self.nulaw(aw)
        r = H*self.fsat(wd) - self.a*u*wx
        out = sf.rfft(r, axis=-1, workers=WORKERS) + self.ik*sf.rfft(nu*wx, axis=-1, workers=WORKERS)
        return out*self.mask
    def setbase(self, oh0):
        super().setbase(oh0); self.f0=self.fsat(self.wd0); self.fp0=self.dfsat(self.wd0)
    def jvp(self, dh):
        N, NM, PAD = self.N, self.NM, self.PAD
        dh = dh*self.mask
        irf = lambda X, n=N: sf.irfft(X, n=n, axis=-1, workers=WORKERS)
        rf = lambda X: sf.rfft(X, axis=-1, workers=WORKERS)
        dwd = irf(dh); dwx = irf(self.ik*dh); dH = irf(self.hm*dh); du = irf(-self.invk*dh)
        big = np.zeros(dh.shape[:-1]+(NM//2+1,), complex); big[..., :N//2] = dh[..., :N//2]
        dwf = irf(big, NM)*PAD
        B = rf(self.sg*dwf)[..., :N//2+1]/PAD
        del big, dwf
        daw = irf(B*self.Gh)
        dr = dH*self.f0 + self.H0*self.fp0*dwd - self.a*(du*self.wx0 + self.u0*dwx)
        out = rf(dr) + self.ik*rf(self.dnu*daw*self.wx0 + self.nu0f*dwx)
        return out*self.mask
class SBr(KBr):
    def __init__(s,N,a,kern='H',S=None,sig=0.03):
        s.sig=sig; s.N=N
        s.m=SatModel(N,4,sig,nu0=1e-3,alpha=3.5,a=a,crit=10.0,delta=2.0,P=1.0); s.K=s.m.K
        s.set_kern(kern); s.m.S=S
    def set_kern(s,kern):
        if kern=='H': s.m.set_kernel(0.0)
        elif kern=='first': s.m.set_kernel(0.0,True)
        else: s.m.set_kernel(float(kern))
def eig_max(br,b,al):
    ev=np.linalg.eigvals(br.J(b,al)); i=np.argmax(ev.real); return complex(ev[i])
