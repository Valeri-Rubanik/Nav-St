"""Independent Newton solver for the stationary profile of
   w_t + a u w_x = H(w) w + d_x(nu_eff(|w|_s) w_x),  u_x = H(w), periodic [-pi,pi)
Same semi-discretisation as clm_v6d.py (written from scratch, clm_v6d is NOT imported):
 Fourier modes |k| < N/3 (2/3 rule), |w| evaluated on a PAD-times finer grid (zero-padded spectrum of the masked field),
 truncated back to N modes, Gaussian-smoothed (exp(-k^2 sigma^2/2)), nu_eff = nu0 + alpha (aw/crit)^2 * 0.5(1+tanh((aw-crit)/delta)).
Stationary state: F(w)=0 where F is the full right-hand side (masked, at the N-mode level).
Unknowns: odd sine series  w=sum_{k=1}^{K} b_k sin(kx)  (time-stepper end state is exactly odd; NO pi-x symmetry, so all k).
Dense Jacobian by batched central finite differences in the reduced basis; damped Newton with backtracking.
"""
import numpy as np, scipy.fft as sf, scipy.linalg as sl, time, json, sys, os
WORKERS = int(os.environ.get('NEWTON_WORKERS', '4'))
class Model:
    def __init__(self, N, PAD, sigma, nu0=1e-3, alpha=0.025, a=0.5, crit=10.0, delta=2.0, P=2.0):
        self.N, self.PAD, self.sigma, self.nu0, self.alpha, self.a, self.crit, self.delta, self.P = N, PAD, sigma, nu0, alpha, a, crit, delta, P
        self.NM = N*PAD; self.dx = 2*np.pi/N
        k = np.arange(N//2+1).astype(float)            # rfft wave numbers (integers, since domain length 2pi)
        self.k = k; self.mask = (k < N/3.0)           # |k| < (2/3)(pi/dx) = N/3
        self.K = int(np.max(np.nonzero(self.mask)[0]))  # highest retained mode
        self.invk = np.zeros_like(k); self.invk[1:] = 1/k[1:]
        self.Gh = np.exp(-0.5*(k*sigma)**2)
        self.ik = 1j*k
        self.hm = -1j*np.sign(k)
    def nulaw(self, aw):
        return self.nu0 + self.alpha*np.maximum(aw/self.crit, 0)**self.P*0.5*(1+np.tanh((aw-self.crit)/self.delta))
    def Fhat(self, oh):
        """oh: (m, N/2+1) complex half spectrum (any real field). returns masked half spectrum of the full RHS."""
        N, PAD, NM = self.N, self.PAD, self.NM
        oh = oh*self.mask
        irf = lambda X, n=N: sf.irfft(X, n=n, axis=-1, workers=WORKERS)
        wd = irf(oh); wx = irf(self.ik*oh); H = irf(self.hm*oh); u = irf(-self.invk*oh)
        big = np.zeros(oh.shape[:-1]+(NM//2+1,), complex); big[..., :N//2] = oh[..., :N//2]
        wf = irf(big, NM)*PAD
        B = sf.rfft(np.abs(wf), axis=-1, workers=WORKERS)[..., :N//2+1]/PAD
        aw = irf(B*self.Gh)
        nu = self.nulaw(aw)
        r = H*wd - self.a*u*wx
        out = sf.rfft(r, axis=-1, workers=WORKERS) + self.ik*sf.rfft(nu*wx, axis=-1, workers=WORKERS)
        return out*self.mask
    # ---- reduced (odd sine) basis: w=sum b_k sin(kx), rfft coefficient oh_k = -i N/2 b_k
    def b2oh(self, b):
        oh = np.zeros(b.shape[:-1]+(self.N//2+1,), complex); oh[..., 1:self.K+1] = -0.5j*self.N*b; return oh
    def Fred(self, b):
        out = self.Fhat(self.b2oh(b))
        return -2.0/self.N*np.imag(out[..., 1:self.K+1])      # = 2/N Re(i out_k)
    def field(self, b):
        return sf.irfft(self.b2oh(b), n=self.N, axis=-1)
    def jac(self, b, h=1e-2, batch=None):
        K = self.K; J = np.empty((K, K))
        if batch is None: batch = max(1, int(1.5e7//(self.NM)))   # ~ memory bound on the NM-size complex arrays
        for s in range(0, K, batch):
            e = min(K, s+batch); m = e-s
            Bp = np.tile(b, (m, 1)); Bm = Bp.copy(); idx = np.arange(m)
            Bp[idx, s+idx] += h; Bm[idx, s+idx] -= h
            J[:, s:e] = ((self.Fred(Bp) - self.Fred(Bm))/(2*h)).T
        return J
    def diag(self, b):
        """M, max|wx|, L, relative RHS sup-norm (physical space, masked RHS as in the time-stepper diag)"""
        oh = self.b2oh(b); w = sf.irfft(oh, n=self.N); wx = sf.irfft(self.ik*oh*self.mask, n=self.N)
        rhs = sf.irfft(self.Fhat(oh), n=self.N)
        M = np.abs(w).max(); mwx = np.abs(wx).max()
        return dict(M=float(M), c=float(M*self.alpha/self.crit**2), maxwx=float(mwx), L=float(M/mwx), maxwx_over_M=float(mwx/M),
                    rhs_inf=float(np.abs(rhs).max()), rhs_rel=float(np.abs(rhs).max()/M))
    def fullres(self, b):  # residual measure: sup-norm in physical space of masked RHS
        return float(np.abs(sf.irfft(self.Fhat(self.b2oh(b)), n=self.N)).max())

def newton(mod, b, tol_rel=1e-10, maxit=40, h=1e-2, verbose=True, log=print, jac_reuse=False):
    """Damped Newton. converged when rhs_rel<tol_rel or stagnates at roundoff floor (reported)."""
    hist = []; J = None; t0 = time.time()
    f = mod.Fred(b[None])[0]
    def nrm(f_, b_):  # relative sup-norm of physical RHS
        return mod.fullres(b_)/np.abs(mod.field(b_)).max()
    r = nrm(f, b)
    for it in range(maxit):
        if r < tol_rel: break
        if J is None or not jac_reuse: J = mod.jac(b, h=h)
        Jc = np.linalg.cond(J,1) if mod.K<800 else float('nan')
        lu = sl.lu_factor(J, overwrite_a=True, check_finite=False)
        db = sl.lu_solve(lu, -f, check_finite=False)
        lam = 1.0; ok = False
        for _ in range(30):
            bn = b + lam*db; fn = mod.Fred(bn[None])[0]; rn = nrm(fn, bn)
            if np.isfinite(rn) and rn < r*(1-1e-4*lam): ok = True; break
            lam *= 0.5
        hist.append(dict(it=it, rel_res=r, lam=lam if ok else 0.0, step_rel=float(np.linalg.norm(lam*db)/np.linalg.norm(b)), t=time.time()-t0))
        if verbose: log(f'   newton it={it} rel_res={r:.3e} lam={lam if ok else 0:.3g} |db|/|b|={hist[-1]["step_rel"]:.3e} cond~{Jc:.2e} t={time.time()-t0:.0f}s')
        if not ok:
            if verbose: log('   line search failed -> stagnation (roundoff floor?)')
            break
        b, f, r = bn, fn, rn
        if hist[-1]['step_rel'] < 1e-12 and r < 1e-7: break   # converged: update below double-precision resolution
    return b, r, hist, J

def sol_from_field(w, K):
    """odd sine coefficients b_k of a real field w sampled on N-grid x=-pi+i dx"""
    N = len(w); x = -np.pi + 2*np.pi*np.arange(N)/N
    F = np.fft.rfft(w)       # w=sum b_k sin(kx) at x_i=-pi+i dx -> rfft k-th = sum w_i e^{-ik i dx 2pi/N...}; include the shift e^{-ik(-pi)}
    ph = np.exp(1j*np.arange(len(F))*np.pi)          # value at x=-pi shift: w(x)=sum c_k e^{ikx}, F_k = N c_k e^{-ik pi}
    c = F*ph/N                                       # c_k, k>=0
    # w = sum_{k>0} (c_k e^{ikx} + conj) => odd part: b_k = -2 Im(c_k)... (w=sum 2Re(c_k e^{ikx}) = 2(Re c cos - Im c sin))
    return -2.0*np.imag(c[1:K+1]), 2.0*np.real(c[:K+1])

def resize(b, K_new):
    out = np.zeros(K_new); n = min(len(b), K_new); out[:n] = b[:n]; return out
