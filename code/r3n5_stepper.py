"""r3n5: copy of the clm_v6d.py time stepper (IMEX ARS(4,4,3), same discrete operator, adaptive step h=min(dt0, CW/max|w|, T-t)), written on the rfft half-spectrum.
 Equivalence to clm_v6d's F is verified in r3n5_check.py. clm_v6d.py itself is not modified/imported."""
import numpy as np, scipy.fft as sf, os
nu0, delta, crit, sigma_def = 1e-3, 2.0, 10.0, 0.03
Aim = np.array([[0,0,0,0,0],[0,.5,0,0,0],[0,1/6,.5,0,0],[0,-.5,.5,.5,0],[0,1.5,-1.5,.5,.5]])
Aex = np.array([[0,0,0,0,0],[.5,0,0,0,0],[11/18,1/18,0,0,0],[5/6,-5/6,.5,0,0],[.25,1.75,.75,-1.75,0]])
class Stepper:
    def __init__(self, N, PAD, sigma=sigma_def, alpha=0.025, a=0.5, P=2.0, C=1.0, CW=0.05, nu0=nu0, delta=delta, crit=crit):
        self.N, self.PAD, self.sigma, self.alpha, self.a, self.P, self.C, self.CW, self.nu0, self.delta, self.crit = N, PAD, sigma, alpha, a, P, C, CW, nu0, delta, crit
        self.NM = N*PAD
        k = np.arange(N//2+1).astype(float); self.k = k; self.mask = (k < N/3.0)
        self.ik = 1j*k; self.hm = -1j*np.sign(k); self.invk = np.zeros_like(k); self.invk[1:] = 1/k[1:]
        self.Gh = np.exp(-0.5*(k*sigma)**2); self.k2 = k*k
    def nulaw(self, aw): return self.nu0 + self.alpha*np.maximum(aw/self.crit, 0)**self.P*0.5*(1+np.tanh((aw-self.crit)/self.delta))
    def fields(self, oh):
        N, NM, PAD = self.N, self.NM, self.PAD
        wd = sf.irfft(oh, n=N)
        big = np.zeros(NM//2+1, complex); big[:N//2] = oh[:N//2]
        wf = sf.irfft(big, n=NM)*PAD
        B = sf.rfft(np.abs(wf))[:N//2+1]/PAD
        aw = sf.irfft(B*self.Gh, n=N)
        return wd, aw
    def F(self, oh, num):
        N = self.N; oh = oh*self.mask; wd, aw = self.fields(oh)
        H = sf.irfft(self.hm*oh, n=N); wx = sf.irfft(self.ik*oh, n=N); nu = self.nulaw(aw)
        r = H*wd
        if self.a != 0.0: r = r - self.a*sf.irfft(-self.invk*oh, n=N)*wx
        return (sf.rfft(r) + self.ik*sf.rfft((nu - self.C*num)*wx))*self.mask
    def num_of(self, aw): return self.nu0 + self.alpha*(aw.max()/self.crit)**self.P
    def step(self, oh, dt0, Tleft):
        wd, aw = self.fields(oh*self.mask); m = np.max(np.abs(wd)); num = self.num_of(aw)
        h = min(dt0, self.CW/max(m, 1e-12), Tleft)
        L = -self.C*num*self.k2
        Y = [None]*5; Fy = [None]*5; Y[0] = oh; Fy[0] = self.F(oh, num)
        for i in range(1, 5):
            rhs = oh + h*sum(Aex[i, j]*Fy[j] for j in range(i)) + h*sum(Aim[i, j]*L*Y[j] for j in range(1, i))
            Y[i] = rhs/(1 - h*Aim[i, i]*L)
            if i < 4: Fy[i] = self.F(Y[i], num)
        return Y[4], h, m, num, aw
