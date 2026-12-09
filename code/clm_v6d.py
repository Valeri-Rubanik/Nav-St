# 1D CLM family w_t + a u w_x = H(w) w + d/dx(nu_eff w_x), u_x = H w
# nu_eff = nu0 + alpha*(|w|_s/crit)^P * (1/2)(1+tanh((|w|_s-crit)/delta))
# clm_v6z: identical numerics to clm_v6x; adds diagnostics (width L, ||w_t||_inf/M, switch factor, shelf fraction) at output times
# IMEX ARS(4,4,3): implicit L = -C*num*k^2 with num = nu0+alpha*(max|w|_s/crit)^P (per step); explicit: rest incl. d/dx((nu_eff - C*num) w_x)
import numpy as np, sys, os, time, json
nu0, delta = float(os.environ.get('NU0','1e-3')), float(os.environ.get('DELTA','2.0')); crit = float(os.environ.get('CRIT','10')); sigma = float(os.environ.get('SIGMA','0.03'))
P = float(os.environ.get('P','2')); C = float(os.environ.get('IMEX_C','1')); CW = float(os.environ.get('CW','0.05'))
BIG = 1e8
OUTDIR = os.environ.get('OUTDIR','.')   # output directory for diag6_/wend6_/hist6_/spec6_ files
Aim = np.array([[0,0,0,0,0],[0,.5,0,0,0],[0,1/6,.5,0,0],[0,-.5,.5,.5,0],[0,1.5,-1.5,.5,.5]])
Aex = np.array([[0,0,0,0,0],[.5,0,0,0,0],[11/18,1/18,0,0,0],[5/6,-5/6,.5,0,0],[.25,1.75,.75,-1.75,0]])
def run(N, alpha, a, dt0, T, tag):
    x = np.linspace(-np.pi, np.pi, N, endpoint=False); dx = 2*np.pi/N
    k = np.fft.fftfreq(N, d=dx)*2*np.pi; ik = 1j*k; hm = -1j*np.sign(k)
    invk = np.zeros(N); invk[k!=0] = 1/np.abs(k[k!=0])
    mask = np.abs(k) < (2/3)*(np.pi/dx); G = np.exp(-0.5*(k*sigma)**2); k2 = k*k
    PAD = int(os.environ.get('PAD','1')); NM = N*PAD; Gh = G[:N//2+1]
    def smooth_abs(oh):
        wd = np.fft.ifft(oh).real
        if PAD <= 1: return wd, np.fft.ifft(np.fft.fft(np.abs(wd))*G).real
        # |w| on PAD-times finer grid: zero-pad masked spectrum (Nyquist bin of N is masked to 0), scale by PAD
        big = np.zeros(NM//2+1, complex); big[:N//2] = oh[:N//2]
        wf = np.fft.irfft(big, n=NM)*PAD
        B = np.fft.rfft(np.abs(wf))[:N//2+1]/PAD      # truncate back to N modes, scale back
        return wd, np.fft.irfft(B*Gh, n=N)
    def nulaw(aw): return nu0 + alpha*np.maximum(aw/crit,0)**P*0.5*(1+np.tanh((aw-crit)/delta))
    def F(oh, num):   # explicit part, Fourier in/out
        oh = oh*mask; wd, aw = smooth_abs(oh)
        H = np.fft.ifft(hm*oh).real; wx = np.fft.ifft(ik*oh).real
        nu = nulaw(aw)
        r = H*wd
        if a != 0.0: r -= a*np.fft.ifft(-invk*oh).real*wx
        return (np.fft.fft(r) + ik*np.fft.fft((nu - C*num)*wx))*mask
    def diag(oh, t):   # read-only diagnostics on current state (does not touch the time stepping)
        ohm = oh*mask; wd = np.fft.ifft(ohm).real; wx = np.fft.ifft(ik*ohm).real
        _, aw = smooth_abs(ohm)
        rhs = np.fft.ifft(F(oh, 0.0)).real          # full w_t: F with num=0 equals explicit+implicit parts (C*num terms cancel)
        M = float(np.max(np.abs(wd))); iM = int(np.argmax(np.abs(wd))); iX = int(np.argmax(np.abs(wx))); mwx = float(np.abs(wx[iX]))
        S = 0.5*(1+np.tanh((aw-crit)/delta)); nu = nulaw(aw)
        plat = np.abs(wd) >= 0.5*M
        sg = np.sign(wd); zc = np.where(sg != np.roll(sg,-1))[0]    # zero crossings between i and i+1
        xz = x[zc] + dx*wd[zc]/(wd[zc]-np.roll(wd,-1)[zc]) if len(zc) else np.array([np.nan])
        dz = np.abs((x[iX]-xz+np.pi)%(2*np.pi)-np.pi); jz = int(np.argmin(dz)) if len(zc) else 0
        # fine-grid (x8 spectral interpolation) sup of |w_x| as check on grid sampling of the max
        NF = 8*N; bigx = np.zeros(NF//2+1, complex); bigx[:N//2] = (ik*ohm)[:N//2]; wxf = np.fft.irfft(bigx, n=NF)*8
        return dict(t=float(t), M=M, maxwx=mwx, L=M/mwx, maxwx_f8=float(np.abs(wxf).max()), x_M=float(x[iM]), x_wx=float(x[iX]), w_at_xwx=float(wd[iX]),
                    x_zero_near_wx=float(xz[jz]), dist_wx_zero=float(dz[jz]), x_zeros=[float(v) for v in xz[:6]],
                    rhs_inf=float(np.max(np.abs(rhs))), rhs_rel=float(np.max(np.abs(rhs)))/M, x_rhs=float(x[int(np.argmax(np.abs(rhs)))]),
                    aws_max=float(aw.max()), S_atM=float(S[iM]), S_at_awmax=float(S[int(np.argmax(aw))]), S_min_plat=float(S[plat].min()),
                    frac_below=float(np.mean(aw < crit)), frac_plat_below=float(np.mean(aw[plat] < crit)), nu_atM=float(nu[iM]), M_over_crit=M/crit)
    DOUT = float(os.environ.get('DOUT','0.5')); tnext = DOUT; dhist = []
    w = eval(os.environ.get('IC','np.sin(x)')); oh = np.fft.fft(w)*mask
    t = 0.0; nsteps = 0; nan_t = None; peak = (1.0, 0.0); hist = []; snaps = {}; thr = [3,5,10,15,20,30,50,100,1000]; xth=[10,30,50,100,300,1000,1e4]; xings={}; mprev=None; HE=int(os.environ.get('HISTEVERY','50')); tprev=0.0
    with np.errstate(all='ignore'):
        while t < T-1e-12:
            wd, aw = smooth_abs(oh); m = np.max(np.abs(wd))
            num = nu0 + alpha*(aw.max()/crit)**P
            h = min(dt0, CW/max(m,1e-12), T-t)
            L = -C*num*k2
            Y = [None]*5; Fy = [None]*5
            Y[0] = oh; Fy[0] = F(oh, num)
            for i in range(1,5):
                rhs = oh + h*sum(Aex[i,j]*Fy[j] for j in range(i)) + h*sum(Aim[i,j]*L*Y[j] for j in range(1,i))
                Y[i] = rhs/(1 - h*Aim[i,i]*L)
                if i < 4: Fy[i] = F(Y[i], num)
            oh = Y[4]; t += h; nsteps += 1
            m = np.max(np.abs(np.fft.ifft(oh).real))
            if not np.isfinite(m) or m > BIG: nan_t = t; break
            if m > peak[0]: peak = (m, t)
            if mprev is not None:
                for th in xth:
                    if th not in xings and m > th >= mprev:
                        xings[th] = tprev + (t-tprev)*(np.log(th)-np.log(mprev))/(np.log(m)-np.log(mprev))
            mprev = m; tprev = t
            if nsteps % HE == 0: hist.append((t, m, h, num))
            for th in thr:
                if m > th and th not in snaps: snaps[th] = (t, np.fft.ifft(oh).real.copy())
            if t >= tnext - 1e-9:
                dg = diag(oh, t); dhist.append(dg); tnext += DOUT
                print('DIAG t=%.4f M=%.6f L=%.6f maxwx=%.3f x_wx=%.4f dz=%.4f rhs/M=%.3e S_atM=%.4f Smin_plat=%.4f frac_below=%.4f'%(t,dg['M'],dg['L'],dg['maxwx'],dg['x_wx'],dg['dist_wx_zero'],dg['rhs_rel'],dg['S_atM'],dg['S_min_plat'],dg['frac_below']), file=sys.stderr, flush=True)
            if os.environ.get('PROG') and nsteps % 5000 == 0: print('PROG t=%.4f max=%.4f dt=%.2e num=%.3g'%(t,m,h,num), file=sys.stderr, flush=True)
    kk = np.abs(k); kc = kk[mask].max(); band = mask & (kk > 0.9*kc)
    def tailof(v):
        q = np.abs(np.fft.fft(v)); q = q/q.max(); return float(f"{q[band].max():.2g}")
    w = np.fft.ifft(oh).real
    out = dict(N=N, alpha=alpha, a=a, P=P, C=C, dt0=dt0, T=T, nan_t=nan_t, peak=round(peak[0],5), t_peak=round(peak[1],4), nsteps=nsteps,
               snaps={th:(round(tv,4), tailof(v)) for th,(tv,v) in snaps.items()}, xings={th:float(v) for th,v in xings.items()}, peak_full=float(peak[0]), t_peak_full=float(peak[1]))
    if nan_t is None:
        hh = np.array(hist); late = hh[hh[:,0] > T-1.0]
        out.update(w_end=round(float(np.max(np.abs(w))),5), tail_end=tailof(w), late_min=round(float(late[:,1].min()),5), late_max=round(float(late[:,1].max()),5),
                   num_end=float(f"{hh[-1,3]:.4g}"), walpha=round(float(np.max(np.abs(w)))*alpha,3))
    with np.errstate(all='ignore'): out['diag_end'] = diag(oh, t)
    out['diag_hist'] = dhist
    if tag:
        with open(os.path.join(OUTDIR,f"diag6_{tag}.json"), 'w') as fh: json.dump(dict(diag_end=out['diag_end'], diag_hist=dhist), fh)
        np.save(os.path.join(OUTDIR,f"wend6_{tag}.npy"), w); np.save(os.path.join(OUTDIR,f"hist6_{tag}.npy"), np.array(hist))
        q = np.abs(np.fft.fft(w))/N; o = np.argsort(kk); np.save(os.path.join(OUTDIR,f"spec6_{tag}.npy"), np.c_[kk[o], (q/q.max())[o]])
    return out
if __name__ == "__main__":
    N=int(sys.argv[1]); alpha=float(sys.argv[2]); a=float(sys.argv[3]); dt0=float(sys.argv[4]); T=float(sys.argv[5])
    t0=time.time(); tag=os.environ.get('TAG','')+f"v5p{P}_N{N}_al{alpha}_a{a}_dt{dt0}"
    r=run(N,alpha,a,dt0,T,tag); r['wall']=round(time.time()-t0,1)
    dh = r.pop('diag_hist'); de = r.pop('diag_end'); print(r)
    print('R3JSON ' + json.dumps(dict(res={k:(float(v) if isinstance(v,np.floating) else v) for k,v in r.items() if k not in ('snaps','xings')}, crit=crit, sigma=sigma, PAD=int(os.environ.get('PAD','1')), diag_end=de, diag_hist=dh)), flush=True)
