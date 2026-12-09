"""r3alt_march: time marching from IC sin x with SDIRK2 (L-stable, gamma=1-sqrt2/2, 2 stages, order 2) + inexact Newton-Krylov (GMRES, sparse-LU preconditioner of frozen-coefficient FD operator),
 adaptive dt = min(dtmax, eta*max|w|/max|F|).  Stage 2 (march) until ||F||_inf/M^2 < tol_march; then 'polish' = pseudo-transient backward Euler (dt grows x3 each step) = Newton-Krylov for F=0.
 usage: r3alt_march.py N dtmax [--tag t] [--tol_march 1e-6] [--eta 0.1] [--T 60] [--polish 1] [--init file.npy]"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time, json, argparse
# (modules are imported from the directory of this script)
from r3alt_core import Alt
ap = argparse.ArgumentParser(); ap.add_argument('N', type=int); ap.add_argument('dtmax', type=float)
ap.add_argument('--tag', default=''); ap.add_argument('--tol_march', type=float, default=1e-6); ap.add_argument('--eta', type=float, default=0.1)
ap.add_argument('--T', type=float, default=80.0); ap.add_argument('--polish', type=int, default=1); ap.add_argument('--init', default=None)
ap.add_argument('--maxsteps', type=int, default=200000); ap.add_argument('--tolR', type=float, default=1e-10); ap.add_argument('--p', type=float, default=2.0)
A = ap.parse_args(); N = A.N
tag = f'N{N}_dt{A.dtmax:g}{A.tag}'
def log(s): print(time.strftime('%H:%M:%S'), s, flush=True)
m = Alt(N, p=A.p); x = m.x
w = np.sin(x) if A.init is None else np.load(A.init)
gam = 1 - np.sqrt(2)/2
stats = dict(newton=0, gmres=0, fails=0)
def newton_stage(Y, rhs, c, lu, tolR, M):
    """solve Y - rhs - c F(Y) = 0"""
    FY = m.F(Y); R = Y - rhs - c*FY; r0 = np.abs(R).max()
    for it in range(25):
        rn = np.abs(R).max()
        if rn <= tolR*max(M, 1.0): return Y, FY, it, True
        eps0 = 1e-7*max(np.linalg.norm(Y), 1e-8)
        def mv(v):
            nv = np.linalg.norm(v); 
            if nv == 0: return np.zeros_like(v)
            e = eps0/nv
            return v - c*(m.F(Y + e*v) - FY)/e
        Aop = spl.LinearOperator((N, N), matvec=mv, dtype=float)
        Pop = spl.LinearOperator((N, N), matvec=lambda v: lu.solve(v), dtype=float)
        cnt = [0]
        def cb(_): cnt[0] += 1
        d, info = spl.gmres(Aop, -R, M=Pop, rtol=1e-3, restart=40, maxiter=3, callback=cb, callback_type='pr_norm')
        stats['gmres'] += cnt[0]; stats['newton'] += 1
        lam = 1.0
        while lam > 1e-3:
            Yn = Y + lam*d; Fn = m.F(Yn); Rn = Yn - rhs - c*Fn
            if np.linalg.norm(Rn) < (1 - 1e-4*lam)*np.linalg.norm(R) or np.abs(Rn).max() <= tolR*max(M, 1.0): break
            lam *= 0.5
        else:
            return Y, FY, it, False
        Y, FY, R = Yn, Fn, Rn
    return Y, FY, 25, np.abs(R).max() <= 10*tolR*max(M, 1.0)
def step(w, dt, scheme='sdirk2', tolR=A.tolR):
    M = np.abs(w).max(); L = m.lin_sparse(w); I = sp.identity(N, format='csc')
    if scheme == 'be':
        lu = spl.splu((I - dt*L).tocsc()); Y, FY, it, ok = newton_stage(w.copy(), w, dt, lu, tolR, M); return Y, ok, it
    c = dt*gam; lu = spl.splu((I - c*L).tocsc())
    F0 = m.F(w)
    Y1, F1, it1, ok1 = newton_stage(w + c*F0*0 + 0.0, w, c, lu, tolR, M)
    if not ok1: return w, False, it1
    rhs2 = w + dt*(1 - gam)*F1
    Y2, F2, it2, ok2 = newton_stage(Y1.copy(), rhs2, c, lu, tolR, M)
    return Y2, ok2, it1 + it2
def diag(w):
    F, d = m.F(w, parts=True); M = np.abs(w).max(); wx = m.d1(w)
    return dict(M=float(M), c=float(M*m.alpha/m.crit**2), maxwx=float(np.abs(wx).max()), res=float(np.abs(F).max()/M**2), numax=float(d['nu'].max()), numean=float(d['nu'].mean()), awmax=float(d['aw'].max()), awmin=float(d['aw'].min()))
t = 0.0; n = 0; dt = 1e-3; hist = []; t0 = time.time(); status = 'T_reached'
log(f'{tag}: N={N} h={m.h:.3e} W={m.W} dtmax={A.dtmax} eta={A.eta} tol_march={A.tol_march} p={A.p}')
Fn0 = m.F(w)
while t < A.T and n < A.maxsteps:
    M = np.abs(w).max(); Fi = np.abs(m.F(w)).max(); res = Fi/M**2
    if res < A.tol_march and t > 0.5: status = 'marched'; break
    dtc = min(A.dtmax, A.eta*M/max(Fi, 1e-300), 1.5*dt)
    while True:
        Yn, ok, its = step(w, dtc)
        if ok and np.all(np.isfinite(Yn)): break
        stats['fails'] += 1; dtc *= 0.5
        if dtc < 1e-12: status = 'FAIL_dt'; break
    if status == 'FAIL_dt': break
    w = Yn; t += dtc; n += 1; dt = dtc
    if n % 50 == 0 or n < 5:
        d = diag(w); hist.append(dict(t=t, n=n, dt=dtc, **d)); log(f'n={n} t={t:.5f} dt={dtc:.2e} M={d["M"]:.4f} c={d["c"]:.7f} res/M2={d["res"]:.2e} newton_its={its} gm={stats["gmres"]} nF={m.nF} wall={time.time()-t0:.0f}s')
d = diag(w); hist.append(dict(t=t, n=n, dt=dt, **d)); march = dict(d, t=t, steps=n, status=status, wall=time.time()-t0, nF=m.nF)
log(f'END MARCH {tag}: status={status} t={t:.4f} steps={n} M={d["M"]:.6f} c={d["c"]:.8f} res/M2={d["res"]:.2e} wall={time.time()-t0:.0f}s stats={stats}')
np.save(f'audit/r3alt_w_{tag}_march.npy', w)
pol = None
def odd_embed(q):
    wv = np.zeros(N); wv[N//2+1:] = q; wv[1:N//2] = -q[::-1]; return wv
if A.polish and status == 'marched':
    # Newton on F(w)=0 inside the odd-symmetric subspace (w_{N/2+j} = -w_{N/2-j}, w_0 = w_{N/2} = 0): the marched state is odd to roundoff (checked), the reflection is an exact symmetry of the scheme.
    asym = float(np.abs(w + np.roll(w[::-1], 1)).max()/np.abs(w).max()); log(f'oddness of marched state: max|w(x)+w(-x)|/M = {asym:.2e}')
    tp = time.time(); q = w[N//2+1:].copy(); resl = []
    for k in range(12):
        wv = odd_embed(q); Fv = m.F(wv); M = np.abs(wv).max(); fr = Fv[N//2+1:]
        res = np.abs(Fv).max()/M**2; resl.append(res); d = diag(wv)
        log(f'newton {k}: M={M:.7f} c={d["c"]:.9f} res/M2={res:.3e}')
        if res < 1e-12 or (k > 1 and res > 0.7*resl[-2] and res < 1e-9): break
        n_ = len(q); Jr = np.empty((n_, n_)); eps = 1e-6*M
        for jx in range(n_):
            e = np.zeros(n_); e[jx] = eps; Fp = m.F(odd_embed(q + e)); Jr[:, jx] = (Fp[N//2+1:] - fr)/eps
        import scipy.linalg as sl_; dq = sl_.solve(Jr, -fr, overwrite_a=True, check_finite=False)
        lam = 1.0
        while lam > 1e-3:
            qn = q + lam*dq; Fn = m.F(odd_embed(qn)); rn = np.abs(Fn).max()
            if rn < np.abs(Fv).max()*(1 - 1e-4*lam): break
            lam *= 0.5
        q = qn
    w = odd_embed(q); d = diag(w); pol = dict(d, wall=time.time()-tp, iters=k+1, lam_last=lam, oddness=asym)
    log(f'END POLISH {tag}: c={d["c"]:.10f} M={d["M"]:.8f} res/M2={d["res"]:.3e}')
    np.save(f'audit/r3alt_w_{tag}.npy', w)
# refined max (spectral interpolation of the final grid values, 8x)
wh = np.fft.rfft(w); NF = 8*N; big = np.zeros(NF//2+1, complex); big[:len(wh)-1] = wh[:-1]; wf = np.fft.irfft(big, n=NF)*8
Mfine = float(np.abs(wf).max()); wx = m.d1(w); Lw = float(np.abs(w).max()/np.abs(wx).max())
res = dict(tag=tag, N=N, dtmax=A.dtmax, eta=A.eta, p=A.p, march=march, polish=pol, final=diag(w), M_fine=Mfine, c_fine=float(Mfine*m.alpha/m.crit**2), L=Lw, stats=stats, hist=hist, h=m.h, W=m.W,
           profile=dict(wmax_at_x=float(x[np.argmax(np.abs(w))]), wx_at=float(x[np.argmax(np.abs(wx))])))
json.dump(res, open(f'audit/r3alt_run_{tag}.json', 'w'), indent=1, default=float)
