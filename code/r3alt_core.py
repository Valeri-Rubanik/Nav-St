"""r3alt: independent discretisation of  w_t + a u w_x = H(w) w + d/dx(nu_eff w_x),  u_x = Hw (u^_k = -w^_k/|k|, mean 0), periodic [-pi,pi).
 SPACE: 4th-order finite differences.
   * flux form d/dx(nu w_x): staggered 4th-order (gradient at half nodes 27/24,-1/24; nu at half nodes by 4-point interpolation 9/16,-1/16; divergence 27/24,-1/24) - conservative, no odd/even decoupling.
   * advection a*u*w_x: central 4th-order  (-f2+8f1-8f-1+f-2)/12h.
   * |w|_s = REAL-SPACE convolution of |w| (grid values) with a truncated Gaussian (cut at 8 sigma, trapezoid weights h, renormalised to sum 1) -- no spectral sampling.
   * u and H(w): FFT of the grid values (nonlocal part, shared with main code); validated against direct O(N^2) cot quadrature (r3alt_checks.py).
   * NO 2/3 dealiasing, no filter (see r3alt_march.py for the stability remark).
 TIME: see r3alt_march.py (SDIRK2 + Newton-Krylov (GMRES) with sparse-LU preconditioner; pseudo-transient Newton polish)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
class Alt:
    def __init__(self, N, sigma=0.03, a=0.5, p=2.0, crit=10.0, alpha=0.025, nu0=1e-3, delta=2.0, trunc=8.0):
        self.N, self.sigma, self.a, self.p, self.crit, self.alpha, self.nu0, self.delta = N, sigma, a, p, crit, alpha, nu0, delta
        self.h = 2*np.pi/N; self.x = -np.pi + self.h*np.arange(N)
        k = np.fft.rfftfreq(N, d=1.0/N); self.k = k
        self.hm = -1j*np.sign(k); self.hm[-1] = 0.0                     # Nyquist of H set to 0 (odd symbol)
        self.invk = np.zeros_like(k); self.invk[1:] = 1.0/k[1:]
        self.invk[-1] = 0.0                                             # Nyquist: u^ = 0 (only the even-symbol Nyquist content of w is affected)
        W = int(np.ceil(trunc*sigma/self.h)); self.W = W
        g = np.exp(-0.5*((np.arange(-W, W+1)*self.h)/sigma)**2); self.g = g/g.sum()
        self.nF = 0
    # ---- operators on periodic grid values
    def d1(self, f):  # central 4th-order first derivative
        h = self.h
        return (-np.roll(f, -2) + 8*np.roll(f, -1) - 8*np.roll(f, 1) + np.roll(f, 2))/(12*h)
    def grad_half(self, f):   # (f_x)_{i+1/2}, 4th order
        h = self.h
        return (27*(np.roll(f, -1) - f) - (np.roll(f, -2) - np.roll(f, 1)))/(24*h)
    def to_half(self, f):     # f_{i+1/2}, 4th order
        return (9*(f + np.roll(f, -1)) - (np.roll(f, 1) + np.roll(f, -2)))/16
    def div_half(self, Fh):   # (F_x)_i from half-node fluxes F_{i+1/2}, 4th order
        h = self.h
        return (27*(Fh - np.roll(Fh, 1)) - (np.roll(Fh, -1) - np.roll(Fh, 2)))/(24*h)
    def smooth_abs(self, w):
        W = self.W; ext = np.concatenate([w[-W:], w, w[:W]])
        return np.convolve(np.abs(ext), self.g, mode='valid')          # real-space trapezoid convolution, periodic extension
    def nulaw(self, aw):
        return self.nu0 + self.alpha*np.maximum(aw/self.crit, 0)**self.p*0.5*(1 + np.tanh((aw - self.crit)/self.delta))
    def uH(self, w):
        wh = np.fft.rfft(w)
        u = np.fft.irfft(-self.invk*wh, n=self.N); H = np.fft.irfft(self.hm*wh, n=self.N)
        return u, H
    def F(self, w, parts=False):
        self.nF += 1
        u, H = self.uH(w); aw = self.smooth_abs(w); nu = self.nulaw(aw)
        diff = self.div_half(self.to_half(nu)*self.grad_half(w))
        adv = -self.a*u*self.d1(w); st = H*w
        if parts: return st + adv + diff, dict(stretch=st, adv=adv, diff=diff, aw=aw, nu=nu, u=u, H=H)
        return st + adv + diff
    # ---- sparse linear part (frozen nu, u) used as preconditioner
    def lin_sparse(self, w):
        N, h = self.N, self.h
        u, _ = self.uH(w); nu = self.nulaw(self.smooth_abs(w))
        nuh = (9*(nu + np.roll(nu, -1)) - (np.roll(nu, 1) + np.roll(nu, -2)))/16          # nu_{i+1/2}
        rows = np.arange(N)
        def S(off, coef): return sp.csr_matrix((coef, (rows, (rows + off) % N)), shape=(N, N))
        # flux F_{i+1/2} = nuh_i * (27(w_{i+1}-w_i) - (w_{i+2}-w_{i-1}))/(24h) ;  div_i = (27(F_i - F_{i-1}) - (F_{i+1} - F_{i-2}))/(24h)
        z = np.zeros(N)
        def Fcoef(off):  # coefficient vector (over i) of w_{i+off} in F_{i+1/2}/nuh_i  (before multiplying by nuh_i)
            return {-1: 1/(24*h), 0: -27/(24*h), 1: 27/(24*h), 2: -1/(24*h)}.get(off, 0.0)
        Lm = sp.csr_matrix((N, N))
        # build G (grad_half) as sparse, then Lm = D_half * diag(nuh) * G
        G = sum(S(o, np.full(N, Fcoef(o))) for o in (-1, 0, 1, 2))
        Dh = sp.csr_matrix(((27*(S(0, np.ones(N)) - S(-1, np.ones(N))) - (S(1, np.ones(N)) - S(-2, np.ones(N))))/(24*h)))
        Ld = Dh @ sp.diags(nuh) @ G
        D1 = (-S(2, np.ones(N)) + 8*S(1, np.ones(N)) - 8*S(-1, np.ones(N)) + S(-2, np.ones(N)))/(12*h)
        La = -self.a*sp.diags(u) @ D1
        return (Ld + La).tocsc()
