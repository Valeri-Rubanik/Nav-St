"""r3n3: analytic (exact) linearisation of the r3_newton.Model right-hand side (r3_newton.py is NOT modified).
 J.v for a batch of half-spectra v (masked), parity sectors, dense builders, Newton with analytic odd-sector Jacobian."""
import os as _os
import numpy as np, scipy.fft as sf, os, sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'.'))
import r3_newton as rn
WORKERS = rn.WORKERS

class LinModel(rn.Model):
    def setbase(self, oh0):
        """precompute the base-state fields for the linearisation; oh0: (N/2+1,) complex half spectrum"""
        N, NM, PAD = self.N, self.NM, self.PAD
        oh0 = oh0*self.mask
        irf = lambda X, n=N: sf.irfft(X, n=n, axis=-1, workers=WORKERS)
        self.oh0 = oh0
        self.wd0 = irf(oh0); self.wx0 = irf(self.ik*oh0); self.H0 = irf(self.hm*oh0); self.u0 = irf(-self.invk*oh0)
        big = np.zeros(NM//2+1, complex); big[:N//2] = oh0[:N//2]
        wf = irf(big, NM)*PAD
        self.sg = np.sign(wf)
        B = sf.rfft(np.abs(wf), workers=WORKERS)[:N//2+1]/PAD
        self.aw0 = irf(B*self.Gh)
        aw = self.aw0; c, p, d = self.crit, self.P, self.delta
        t = np.tanh((aw-c)/d); S = 0.5*(1+t)
        pos = np.maximum(aw/c, 0)
        dpos = np.where(aw > 0, p/c*np.maximum(aw/c, 0)**(p-1), 0.0)
        self.nu0f = self.nu0 + self.alpha*pos**p*S
        self.dnu = self.alpha*(dpos*S + pos**p*0.5*(1-t**2)/d)
    def jvp(self, dh):
        """dh: (m, N/2+1) complex masked half spectra -> J dh (masked half spectra of the rhs derivative)"""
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
        dr = dH*self.wd0 + self.H0*dwd - self.a*(du*self.wx0 + self.u0*dwx)
        out = rf(dr) + self.ik*rf(self.dnu*daw*self.wx0 + self.nu0f*dwx)
        return out*self.mask
    # ---- basis conversions
    def odd_to_oh(self, d):   # d: (m,K) sine coeffs
        oh = np.zeros(d.shape[:-1]+(self.N//2+1,), complex); oh[..., 1:self.K+1] = -0.5j*self.N*d; return oh
    def odd_from_oh(self, o): return -2.0/self.N*np.imag(o[..., 1:self.K+1])
    def even_to_oh(self, a):  # a: (m,K+1) cos coeffs k=0..K
        oh = np.zeros(a.shape[:-1]+(self.N//2+1,), complex); oh[..., 0] = self.N*a[..., 0]; oh[..., 1:self.K+1] = 0.5*self.N*a[..., 1:]; return oh
    def even_from_oh(self, o):
        r = np.empty(o.shape[:-1]+(self.K+1,)); r[..., 0] = o[..., 0].real/self.N; r[..., 1:] = 2.0/self.N*o[..., 1:self.K+1].real; return r
    def cross_odd_from_even_out(self, o): return self.odd_from_oh(o)
    def cross_even_from_odd_out(self, o): return self.even_from_oh(o)
    def _build(self, to_oh, from_oh, n, batch=None):
        if batch is None: batch = max(1, int(6e6//self.NM))
        J = np.empty((from_oh(np.zeros((1, self.N//2+1), complex)).shape[-1], n))
        for s in range(0, n, batch):
            e = min(n, s+batch); E = np.zeros((e-s, n)); E[np.arange(e-s), s+np.arange(e-s)] = 1
            J[:, s:e] = from_oh(self.jvp(to_oh(E))).T
        return J
    def jac_odd(self):  return self._build(self.odd_to_oh, self.odd_from_oh, self.K)
    def jac_even(self): return self._build(self.even_to_oh, self.even_from_oh, self.K+1)
    def jac_odd_even_cross(self):   # even input -> odd output, and odd input -> even output (should be ~0)
        A = self._build(self.even_to_oh, self.odd_from_oh, self.K+1)
        B = self._build(self.odd_to_oh, self.even_from_oh, self.K)
        return A, B
    # analytic Jacobian for r3_newton.newton (odd sector); needs setbase first
    def jac(self, b, h=None, batch=None):
        self.setbase(self.b2oh(b)[0] if self.b2oh(b).ndim > 1 else self.b2oh(b))
        return self.jac_odd()

def load_model(N, PAD=4, sigma=0.03, b=None, **kw):
    m = LinModel(N, PAD, sigma, **kw)
    if b is not None:
        oh = m.b2oh(b); oh = oh[0] if oh.ndim > 1 else oh; m.setbase(oh)
    return m
