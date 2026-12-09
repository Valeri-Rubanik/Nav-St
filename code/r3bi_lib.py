"""r3bi common: stationary states of the main-code discretisation (r3_newton.Model / r3n3_lin analytic odd Jacobian), p=1, a=0.5, sigma=0.03, PAD=4."""
import numpy as np, sys, json, scipy.linalg as sl
# (modules are imported from the directory of this script)
import r3_newton as rn, r3n3_lin as L
A_ = 0.5
def model(N, alpha, PAD=4, a=A_):
    return L.LinModel(N, PAD, 0.03, nu0=1e-3, alpha=alpha, a=a, crit=10.0, delta=2.0, P=1.0)
def Jm(m, b, al): m.alpha = al; m.setbase(m.b2oh(b)); return m.jac_odd()
def Ff(m, b, al): m.alpha = al; return m.Fred(b[None])[0]
def Fal(m, b):
    m.alpha = 0.0; f0 = m.Fred(b[None])[0]; m.alpha = 1.0; f1 = m.Fred(b[None])[0]; return f1 - f0
def newton(m, b, al, tol=1e-11, maxit=40, log=None):
    """plain Newton with analytic odd Jacobian; returns b, relres, iterations"""
    nb = np.linalg.norm(b); r = np.inf
    for it in range(maxit):
        f = Ff(m, b, al); r = np.linalg.norm(f)/np.linalg.norm(b)
        if log: log(f'  newton it={it} relF={r:.2e} M={np.abs(m.field(b)).max():.4f}')
        if r < tol: return b, r, it
        J = Jm(m, b, al); d = sl.solve(J, -f, check_finite=False)
        lam = 1.0
        while lam > 1e-3:
            bn = b + lam*d; rn_ = np.linalg.norm(Ff(m, bn, al))/np.linalg.norm(bn)
            if rn_ < r or rn_ < tol: break
            lam *= 0.5
        b = bn
        if np.linalg.norm(lam*d) < 1e-13*np.linalg.norm(b) and rn_ < 1e-8: return b, rn_, it+1
    return b, r, maxit
def w_on_grid(b, N):
    """sum b_k sin(k x) on the ARS grid x_i=-pi+i dx"""
    x = np.linspace(-np.pi, np.pi, N, endpoint=False); k = np.arange(1, len(b)+1)
    return (np.sin(np.outer(x, k)) @ b)
def b_from_grid(w, K):
    return rn.sol_from_field(w, K)[0]
def eig_odd(m, b, al):
    ev = np.linalg.eigvals(Jm(m, b, al)); ev = ev[np.argsort(-ev.real)]; return ev
