"""run_ctrl2 = run_ctrl.py + restart (--restart hist.npz --t0 T): continue from oh_end of a saved history (IMEX one-step: state = oh only).
stability_p2_control: copy of r3n5_run.py (same stepper r3n5_stepper, same fixed point audit/r3n3_sol_N{N}_pad4.npy); changes: outputs go to stability_p2_control/, extra tracking of stationary residual max|RHS|/M and of the zeros of w near x=0 and x=pi (spectral Newton). eps=0 => unperturbed run.
 r3n5: nonlinear perturbation run.  usage: r3n5_run.py FTYPE EPS N [--CW x] [--T x] [--stop dshift|plain|none] [--tag s]
 FTYPE in A (odd gap eigvec), B (even gap eigvec), C (shift mode = w_x), D (random smooth low-k), E (random white band k<=340)
 initial data = Newton fixed point + eps*M*f/max|f| ; same discrete operator/stepper as clm_v6d (r3n5_stepper)."""
import os as _os
import numpy as np, scipy.fft as sf, sys, time, json, argparse
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..'))
import r3n5_stepper as S, r3n3_lin as L
ap = argparse.ArgumentParser(); ap.add_argument('ftype'); ap.add_argument('eps', type=float); ap.add_argument('N', type=int)
ap.add_argument('--CW', type=float, default=0.05); ap.add_argument('--T', type=float, default=20.0); ap.add_argument('--stop', default='dshift'); ap.add_argument('--tag', default='')
ap.add_argument('--PAD', type=int, default=4); ap.add_argument('--tol', type=float, default=1e-8)
ap.add_argument("--restart", default=""); ap.add_argument("--t0", type=float, default=0.0)
A = ap.parse_args(); N, PAD, eps = A.N, A.PAD, A.eps
tag = f'{A.ftype}_eps{eps:g}_N{N}_CW{A.CW:g}{A.tag}'
def log(s): print(time.strftime('%H:%M:%S'), s, flush=True)
b = np.load(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../data',"audit",f"r3n3_sol_N{N}_pad{PAD}.npy")); m = L.LinModel(N, PAD, 0.03); K = m.K
ohs = m.b2oh(b); ohs = ohs[0] if ohs.ndim > 1 else ohs; ohs = ohs*m.mask          # fixed point half spectrum (model convention)
ws = sf.irfft(ohs, n=N); M = float(np.abs(ws).max()); k = m.k
st = S.Stepper(N, PAD, CW=A.CW)
def fine_max(oh):
    NF = 8*N; big = np.zeros(NF//2+1, complex); big[:N//2] = oh[:N//2]; return float(np.abs(sf.irfft(big, n=NF)).max()*8)
# ---- perturbation shape (half spectrum)
m.setbase(ohs)
if A.ftype in 'AB':
    if A.ftype == 'A':
        J = m.jac_odd(); lam, V = np.linalg.eig(J); i = int(np.argmax(lam.real)); v = V[:, i].real; v /= np.linalg.norm(v); lam_f = lam[i].real; foh = m.odd_to_oh(v[None])[0]
    else:
        J = m.jac_even()[1:, 1:]; lam, V = np.linalg.eig(J); wxv = np.arange(1, K+1)*b; wxv /= np.linalg.norm(wxv)
        ov = np.abs(wxv @ (V/np.linalg.norm(V, axis=0))); ish = int(np.argmax(ov)); o = [j for j in np.argsort(-lam.real) if j != ish]; i = o[0]
        v = V[:, i].real; v /= np.linalg.norm(v); lam_f = lam[i].real; ve = np.zeros((1, K+1)); ve[0, 1:] = v; foh = m.even_to_oh(ve)[0]
elif A.ftype == 'C': foh = 1j*k*ohs; lam_f = None
elif A.ftype == 'D':
    rng = np.random.default_rng(12345); foh = np.zeros(N//2+1, complex); kk = np.arange(1, 13)
    a_ = rng.standard_normal(12)/kk; b_ = rng.standard_normal(12)/kk; foh[1:13] = 0.5*N*(a_ - 1j*b_); lam_f = None
elif A.ftype == 'E':
    rng = np.random.default_rng(54321); foh = np.zeros(N//2+1, complex); a_ = rng.standard_normal(340); b_ = rng.standard_normal(340); foh[1:341] = 0.5*N*(a_ - 1j*b_); lam_f = None
else: raise SystemExit('bad ftype')
foh = foh*m.mask; dl = eps*M*foh/fine_max(foh); oh = ohs + dl
log(f'{tag}: N={N} PAD={PAD} M*={M:.5f} c*={M*0.025/100:.6f} lam_lin={lam_f}  |dw|inf/M={np.abs(sf.irfft(dl, n=N)).max()/M:.3e}  CW={A.CW} T={A.T} stop={A.stop}')
# ---- shift-reduced distance
def d_shift(oh, s0):
    w = sf.irfft(oh, n=N); s = s0
    for _ in range(12):
        ph = ohs*np.exp(-1j*k*s); r = w - sf.irfft(ph, n=N); dr = sf.irfft(1j*k*ph, n=N)
        ds = -np.dot(r, dr)/np.dot(dr, dr); s += ds
        if abs(ds) < 1e-14: break
    r = w - sf.irfft(ohs*np.exp(-1j*k*s), n=N)
    return float(np.sqrt(np.mean(r*r))/M), float(np.abs(r).max()/M), float(s)
wxs = sf.irfft(1j*k*ohs, n=N)
def s_init(oh): d = sf.irfft(oh, n=N) - ws; return float(-np.dot(d, wxs)/np.dot(wxs, wxs))
def record(t, oh):
    w = sf.irfft(oh*st.mask, n=N); d = w - ws
    _, aw = st.fields(oh*st.mask); nu = st.nulaw(aw)
    return d, w, aw, nu
def zero_near(oh,x0):
    x=x0
    for _ in range(30):
        e=np.exp(1j*k*x); f=(oh*e).real; f[1:]*=2; fv=f.sum()/N; g=(1j*k*oh*e).real; g[1:]*=2; gv=g.sum()/N
        if gv==0: break
        dx=-fv/gv; x+=dx
        if abs(dx)<1e-15: break
    return float((x+np.pi)%(2*np.pi)-np.pi) if abs(x0)<1 else float(x%(2*np.pi))
if A.restart:
    H0=np.load(A.restart); oh=H0['oh_end'].copy(); s_prev0=float(H0['s'][-1])
rec = []; s_prev = s_init(oh) if not A.restart else s_prev0; t = A.t0; nst = 0; t0 = time.time(); status = 'T_reached'; peak = 0.0; hmin = 1e9
def push(t, oh):
    global s_prev, peak
    d, w, aw, nu = record(t, oh); ds_rms, ds_inf, s = d_shift(oh, s_prev); s_prev = s
    mx = float(np.abs(w).max()); peak = max(peak, mx)
    ohm=oh*st.mask; _,aw2=st.fields(ohm); num=st.num_of(aw2); RHS=st.F(ohm,num)+(-st.C*num*st.k2)*ohm
    res=float(np.abs(sf.irfft(RHS*st.mask,n=N)).max()/M); z0=zero_near(ohm,0.0); zpi=zero_near(ohm,np.pi)
    rec.append(dict(res=res,z0=z0,zpi=zpi,t=t, d_rms=float(np.sqrt(np.mean(d*d))/M), d_inf=float(np.abs(d).max()/M), dsh_rms=ds_rms, dsh_inf=ds_inf, s=s, maxw=mx/M, aw_max=float(aw.max()), nu_max=float(nu.max()), nu_mean=float(nu.mean()), c=mx*0.025/100))
push(t, oh)
with np.errstate(all='ignore'):
    while t < A.T - 1e-12:
        oh, h, mm, num, aw = st.step(oh, 1e-3, A.T - t); t += h; nst += 1; hmin = min(hmin, h)
        every = 50 if t < 0.3 else 1000
        if nst==1 and A.restart: log(f'restart from {A.restart} at t0={A.t0}, s0={s_prev0:.4e}')
        if nst % every == 0:
            mx = float(np.abs(sf.irfft(oh, n=N)).max())
            if not np.isfinite(mx) or mx > 1e3*M: status = 'BLOWUP'; push(t, np.nan_to_num(oh)); break
            push(t, oh); r = rec[-1]
            if nst % (every*10) == 0 and t < 0.3 or nst % 20000 == 0: log(f't={t:.4f} d_rms/M={r["d_rms"]:.3e} dsh_rms/M={r["dsh_rms"]:.3e} s={r["s"]:.3e} max/M={r["maxw"]:.6f}')
            if A.stop == 'dshift' and r['dsh_rms'] <= A.tol: status = 'returned_mod_shift'; break
            if A.stop == 'plain' and r['d_rms'] <= A.tol: status = 'returned_plain'; break
            if A.stop == 'plateau':
                if r['dsh_rms'] <= A.tol: status = 'returned_mod_shift'; break
                if t >= 0.03:
                    j = next((jj for jj in range(len(rec)-1, -1, -1) if rec[jj]['t'] <= t-0.02), None)
                    if j is not None and rec[j]['dsh_rms'] > 0 and np.log(rec[j]['dsh_rms']/r['dsh_rms'])/(t-rec[j]['t']) < 5.0: status = 'plateau_slow_manifold'; break
if status == 'T_reached' and A.stop in ('dshift', 'plateau'): status = 'T_reached_not_below_tol'
push(t, oh)
wall = time.time()-t0
R = {k_: np.array([r[k_] for r in rec]) for k_ in rec[0]}
def fit(series, d0, lo=3, hi=10):
    sel = (series <= d0*np.exp(-lo)) & (series >= d0*np.exp(-hi)) & (series > 3e-9)
    if sel.sum() < 4: return None
    tt = R['t'][sel]; y = np.log(series[sel]); p, cv = np.polyfit(tt, y, 1, cov=True)
    # local slopes in three thirds
    thirds = np.array_split(np.arange(sel.sum()), 3); loc = [float(-np.polyfit(tt[ix], y[ix], 1)[0]) for ix in thirds if len(ix) >= 3]
    return dict(rate=float(-p[0]), rate_err=float(np.sqrt(cv[0, 0])), n=int(sel.sum()), t0=float(tt[0]), t1=float(tt[-1]), local_rates=loc)
res = dict(tag=tag, ftype=A.ftype, eps=eps, N=N, PAD=PAD, CW=A.CW, T_end=t, steps=nst, hmin=hmin, wall=wall, status=status, M=M, lam_lin=lam_f, d0_rms=R['d_rms'][0], d0_inf=R['d_inf'][0],
           fit_plain=fit(R['d_rms'], R['d_rms'][0]), fit_dshift=fit(R['dsh_rms'], R['dsh_rms'][0]) if R['dsh_rms'][0] > 0 else None,
           fit_plain_inf=fit(R['d_inf'], R['d_inf'][0]),
           end=dict(d_rms=R['d_rms'][-1], d_inf=R['d_inf'][-1], dsh_rms=R['dsh_rms'][-1], dsh_inf=R['dsh_inf'][-1], s=R['s'][-1], maxw=R['maxw'][-1], c=R['c'][-1], aw_max=R['aw_max'][-1]),
           peak_maxw_over_M=peak/M, max_maxw_over_M=float(R['maxw'].max()), c_star=M*0.025/100)
# initial-time dsh drop (nonlinear shift part) and crude quality of record
log(f'END {tag}: status={status} T={t:.4f} steps={nst} wall={wall:.0f}s  d_rms/M={R["d_rms"][-1]:.3e} dsh_rms/M={R["dsh_rms"][-1]:.3e} s={R["s"][-1]:.3e} peak max/M={peak/M:.6f} fit_plain={res["fit_plain"]} fit_dshift={res["fit_dshift"]}')
json.dump(res, open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"stability_p2_control/case_{tag}.json"), 'w'), indent=1, default=float)
np.savez_compressed(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'..',f"stability_p2_control/hist_{tag}.npz"), **R, oh_end=oh, oh_star=ohs)
