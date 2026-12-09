"""r3cl part 2/3: (a) alpha_inf fits alpha(M)=alpha_inf-B/M on the long upper-branch continuations (r3cl_cont_*_M3e6.json, N=1024/2048/4096), monotonicity / never-crossing checks, resolution (L/dx),
 Richardson; (b) direct Newton tests (N=1024) from upper-branch profiles scaled to M=1e3..1e6 at alpha = alpha_inf + delta (delta>0: prediction = no stationary state / no convergence; delta<0 controls),
 map of ALL stationary solutions found at alpha>alpha_inf from the branch profiles as initial guesses. usage: r3cl_ainf.py -> audit/r3cl_ainf.json, audit/r3cl_ainf.png"""
import numpy as np, json, sys, time, scipy.linalg as sl
from scipy.optimize import curve_fit
# (modules are imported from the directory of this script)
from r3bi_lib import *
def log(s): print(time.strftime('%H:%M:%S'), s, flush=True)
OUT = {}
# ---------------- (a) fits
def load(N):
    d = json.load(open(f'audit/r3cl_cont_a0.5_N{N}_pad4_M3e6.json')); return d
RES = {}
for N in (1024, 2048, 4096):
    try: d = load(N)
    except Exception as e: log(f'N={N}: not available {e}'); continue
    P = d['points']; f = d['fold']; s = f['s_star']
    U = [p for p in P if p['s'] > s + 0.5]; M = np.array([p['M'] for p in U]); al = np.array([p['alpha'] for p in U]); tau = np.array([p['tau'] for p in U]); res = np.array([p['res'] for p in U])
    r = dict(N=N, alpha_star=f['alpha_star'], M_star=f['M_star'], npts=len(U), M_end=float(M[-1]), alpha_end=float(al[-1]), maxres=float(res.max()), res_end=float(res[-1]),
             min_tau=float(tau.min()), n_tau_neg=int((tau < -1e-9).sum()), alpha_monotone_in_s=bool(np.all(np.diff(al) > -1e-12)), M_monotone=bool(np.all(np.diff(M) > 0)),
             L_over_dx_range=[min(p.get('L_over_dx', np.nan) for p in U), max(p.get('L_over_dx', np.nan) for p in U)], tail_max=max(p.get('tail', np.nan) for p in U), Lw_range=[min(p.get('Lw', np.nan) for p in U), max(p.get('Lw', np.nan) for p in U)])
    fits = {}
    for lo in (2e3, 1e4, 1e5, 1e6):
        sel = M > lo
        if sel.sum() < 6: continue
        try:
            p, cov = curve_fit(lambda M, ainf, B: ainf - B/M, M[sel], al[sel], p0=[al[-1]+1e-8, 2e-2]); rms = float(np.sqrt(np.mean((al[sel] - (p[0] - p[1]/M[sel]))**2)))
            fits[f'q1_M>{lo:g}'] = dict(ainf=float(p[0]), B=float(p[1]), n=int(sel.sum()), rms=rms)
            p2, cov2 = curve_fit(lambda M, ainf, B, q: ainf - B/M**q, M[sel], al[sel], p0=[p[0], p[1], 1.0], maxfev=20000)
            fits[f'freeq_M>{lo:g}'] = dict(ainf=float(p2[0]), B=float(p2[1]), q=float(p2[2]), n=int(sel.sum()))
        except Exception as e: fits[f'M>{lo:g}'] = str(e)
    r['fits'] = fits; ref = fits.get('q1_M>10000') or fits.get('q1_M>2000'); r['alpha_inf'] = ref['ainf']; r['B'] = ref['B']
    r['max_alpha_minus_ainf'] = float((al - r['alpha_inf']).max())      # <0 => never crosses
    r['min_ainf_minus_alpha_over_BM'] = float(((r['alpha_inf'] - al)*M/r['B'])[M > 1e3].min()); r['max_ainf_minus_alpha_over_BM'] = float(((r['alpha_inf'] - al)*M/r['B'])[M > 1e3].max())
    RES[N] = r
    log(f"N={N}: alpha*={f['alpha_star']:.10f} alpha_inf={r['alpha_inf']:.10f} B={r['B']:.5f} window={r['alpha_inf']-f['alpha_star']:.4e} n_tau_neg={r['n_tau_neg']} max(alpha-ainf)={r['max_alpha_minus_ainf']:.2e} Mend={M[-1]:.3g} L/dx={r['L_over_dx_range']} maxres={r['maxres']:.1e}")
OUT['continuation'] = RES
if all(n in RES for n in (1024, 2048, 4096)):
    a = [RES[n]['alpha_inf'] for n in (1024, 2048, 4096)]; s_ = [RES[n]['alpha_star'] for n in (1024, 2048, 4096)]
    for nm, v in (('alpha_inf', a), ('alpha_star', s_)):
        d1, d2 = v[1]-v[0], v[2]-v[1]; ratio = d1/d2 if d2 != 0 else np.nan
        OUT[f'richardson_{nm}'] = dict(values=v, ratio=float(ratio), R_2048_4096=float(v[2] + d2/3.0), R_order2_1024_2048=float(v[1] + d1/3.0), R_over_crit=float((v[2] + d2/3.0)/10))
        log(f'{nm}: N=1024,2048,4096 = {v}; diff ratio {ratio:.4f}; Richardson (order2) -> {v[2]+d2/3.0:.10f} (/crit {(v[2]+d2/3.0)/10:.10f})')
# ---------------- (b) Newton tests at N=1024
N = 1024; m = model(N, 3.5, 4); K = m.K
d = load(1024); P = d['points']; BS = np.load('audit/r3cl_cont_bs_a0.5_N1024_pad4_M3e6.npy')
ifold = [i for i, p in enumerate(P) if p.get('is_fold')]
if ifold: i = ifold[0]; BS[[i, i+1]] = BS[[i+1, i]]                    # record() call order: y1 recorded before the fold point was inserted before it in pts
assert len(BS) == len(P), (len(BS), len(P))
for i, p in enumerate(P): assert abs(np.abs(m.field(BS[i])).max() - p['M']) < 1e-6*p['M'], (i, p['M'])
sf = RES[1024]['fold'] if False else d['fold']['s_star']; Ms = np.array([p['M'] for p in P]); sA = np.array([p['s'] for p in P]); ALs = np.array([p['alpha'] for p in P])
up = np.where(sA > sf + 0.5)[0]
AINF = RES[1024]['alpha_inf']; B = RES[1024]['B']
def resrel(b, al): m.alpha = al; return m.fullres(b)/np.abs(m.field(b)).max()
def scaled(Mt):
    j = up[np.argmin(np.abs(np.log(Ms[up]/Mt)))]; b = BS[j]*(Mt/Ms[j]); return b, j
def my_newton(b, al, maxit=60, tol=1e-9):
    hist = []; b = b.copy()
    for it in range(maxit + 1):
        m.alpha = al; f = m.Fred(b[None])[0]; nf = float(np.linalg.norm(f)); M = float(np.abs(m.field(b)).max()); rr = resrel(b, al)
        hist.append((it, rr, nf/np.linalg.norm(b), M))
        if not np.isfinite(rr): return b, hist, 'nan'
        if rr < tol: return b, hist, 'converged'
        if it == maxit: break
        m.setbase(m.b2oh(b)); J = m.jac_odd()
        try: dlt = sl.solve(J, -f, check_finite=False)
        except Exception: return b, hist, 'singular'
        lam = 1.0
        while lam > 1e-4:
            bn = b + lam*dlt
            if np.linalg.norm(bn) > 0 and np.isfinite(bn).all() and np.linalg.norm(m.Fred(bn[None])[0]) < np.linalg.norm(f)*(1 - 1e-4*lam) + 1e-300: break
            lam *= 0.5
        if lam <= 1e-4: return b, hist, 'stalled(linesearch)'
        b = bn
        if np.abs(m.field(b)).max() > 1e9: return b, hist, 'diverged(M>1e9)'
    return b, hist, 'maxit'
def classify(b, al):
    m.alpha = al; ev = eig_odd(m, b, al); Mv = float(np.abs(m.field(b)).max()); nun = int((ev.real > 1e-7).sum()); return Mv, nun, float(ev[0].real)
tests = []
for delta in (+1e-4, +1e-5, +1e-6, -1e-6, -1e-5):
    al = AINF + delta
    for Mt in (1e3, 1e4, 1e5, 1e6):
        b0, j = scaled(Mt); b, hist, st = my_newton(b0, al)
        rec = dict(delta=delta, alpha=al, M_init=Mt, status=st, its=len(hist) - 1, rr_init=hist[0][1], rr_final=hist[-1][1], relF_over_normb_final=hist[-1][2], M_final=hist[-1][3])
        if st == 'converged' and hist[-1][3] < 1e8:
            Mv, nun, lmax = classify(b, al); rec.update(M_sol=Mv, n_unstable=nun, lam_max=lmax)
        tests.append(rec); log(f"delta={delta:+.0e} M0={Mt:.0e}: {st} its={rec['its']} res {rec['rr_init']:.1e}->{rec['rr_final']:.1e} M_final={rec['M_final']:.5g}" + (f" sol M={rec['M_sol']:.4f} n_unst={rec['n_unstable']} lam_max={rec['lam_max']:.3e}" if 'M_sol' in rec else ''))
OUT['newton_scaled'] = tests
# controls below alpha_inf: expected M_u=B/(ainf-alpha) from various initial M
ctrl = []
for delta in (-1e-5, -1e-6):
    al = AINF + delta; Mu = B/(-delta)
    for fac in (0.3, 1.0, 3.0):
        b0, j = scaled(fac*Mu); b, hist, st = my_newton(b0, al); rec = dict(delta=delta, M_u_pred=Mu, M_init=fac*Mu, status=st, its=len(hist)-1, rr_final=hist[-1][1], M_final=hist[-1][3])
        ctrl.append(rec); log(f"CTRL delta={delta:+.0e} M_u(pred)={Mu:.4g} M0={fac*Mu:.4g}: {st} its={rec['its']} rr={rec['rr_final']:.1e} M_final={rec['M_final']:.5g}")
OUT['newton_ctrl'] = ctrl
# map of solutions at alpha>alpha_inf from ALL branch profiles (and scalings) as initial guesses
maps = {}
for delta in (+1e-6, +1e-5):
    al = AINF + delta; sols = []; nconv = 0; ntot = 0
    for j in range(0, len(BS), 2):
        if Ms[j] < 100: continue
        for fac in (0.5, 1.0, 2.0):
            ntot += 1; b, hist, st = my_newton(BS[j]*fac, al, maxit=40)
            if st == 'converged':
                Mv, nun, lmax = classify(b, al); nconv += 1; sols.append((Mv, nun, lmax))
    arr = np.array(sols) if sols else np.zeros((0, 3))
    uniq = sorted(set(np.round(arr[:, 0], 2))) if len(arr) else []
    maps[f'{delta:+.0e}'] = dict(alpha=al, n_starts=ntot, n_converged=nconv, distinct_M=[float(u) for u in uniq[:20]], n_unstable=sorted(set(int(x) for x in arr[:, 1])) if len(arr) else [])
    log(f'MAP delta={delta:+.0e}: {nconv}/{ntot} starts converged; distinct solution M: {uniq[:10]}')
OUT['map_above_ainf'] = maps
json.dump(OUT, open('audit/r3cl_ainf.json', 'w'), indent=1, default=float)
# ---------------- plot
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
cols = {1024: 'C0', 2048: 'C1', 4096: 'C2'}
for N in RES:
    d_ = load(N); P_ = d_['points']; s_ = d_['fold']['s_star']; U = [p for p in P_ if p['s'] > s_ + 0.5]
    M = np.array([p['M'] for p in U]); al = np.array([p['alpha'] for p in U]); ai = RES[N]['alpha_inf']
    ax[0].plot(M, al - 3.5469, '.-', ms=3, color=cols[N], label=f'N={N}'); ax[0].axhline(ai - 3.5469, color=cols[N], ls=':', lw=0.8)
    ok = (ai - al) > 0
    ax[1].loglog(M[ok], (ai - al)[ok], '.', ms=4, color=cols[N], label=f'N={N}: alpha_inf-alpha, alpha_inf={ai:.9f}'); ax[1].loglog(M, RES[N]['B']/M, '-', lw=0.8, color=cols[N], alpha=0.6)
    ax[2].semilogx(M, (ai - al)*M/RES[N]['B'], '.', ms=3, color=cols[N], label=f'N={N}')
ax[0].set_xscale('log'); ax[0].set_xlabel('M = max|w| (unstable upper branch)'); ax[0].set_ylabel('alpha - 3.5469'); ax[0].set_title('alpha(M): monotone increase to alpha_inf (dotted)'); ax[0].legend(fontsize=7)
ax[1].set_xlabel('M'); ax[1].set_ylabel('alpha_inf - alpha'); ax[1].set_title('alpha_inf - alpha = B/M (lines)'); ax[1].legend(fontsize=6)
ax[2].set_xlabel('M'); ax[2].set_ylabel('(alpha_inf-alpha)*M/B'); ax[2].set_title('ratio to B/M (=1 if q=1)'); ax[2].set_ylim(0.9, 1.1); ax[2].axhline(1, color='k', lw=0.5); ax[2].legend(fontsize=7)
for a_ in ax: a_.grid(alpha=0.3)
plt.tight_layout(); plt.savefig('audit/r3cl_alphaM.png', dpi=110)
log('done')
