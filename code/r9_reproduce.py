"""r9 reproducibility check: recompute key numbers from stored initial guesses (NOT from stored results) and compare with audit/r3_summary_v10.csv values.
Run from the data/ directory: python ../code/r9_reproduce.py   (about 8 min on 8 shared cores in our test; the paper reports about 95 s). Output: audit/r9_reproduce.json + printed table."""
import numpy as np, json, sys, time, subprocess, hashlib, platform, scipy, os
import r3_newton as rn, r3n3_lin as L
_D=os.path.dirname(os.path.abspath(__file__))
T0=time.time(); R=[]
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
def newton(N,sig,P,alpha,a,b,crit=10.0,PAD=4):
    m=L.LinModel(N,PAD,sig,nu0=1e-3,alpha=alpha,a=a,crit=crit,delta=2.0,P=P); b=rn.resize(b,m.K)
    b,r,h,_=rn.newton(m,b,tol_rel=1e-11,maxit=40,verbose=False); return m,b,r
def fine(m,b,fac=16):
    oh=m.b2oh(b); N=m.N; NF=fac*N; big=np.zeros(NF//2+1,complex); big[:N//2+1]=oh[:N//2+1]
    wf=np.fft.irfft(big,n=NF)*fac; wb=np.zeros(NF//2+1,complex); wb[:N//2+1]=(m.ik*oh)[:N//2+1]; wxf=np.fft.irfft(wb,n=NF)*fac
    return float(np.abs(wf).max()),float(np.abs(wxf).max())
def rich(v): return v[2]+(v[2]-v[1])/3,(v[0]-v[1])/(v[1]-v[2])
# 1) c_hat(0.5), p=2, sigma=0.03: N=1024/2048/4096, Richardson
b=np.load('audit/r3ca_b_a0.5_N1024_pad4.npy'); cs=[]
for N in (1024,2048,4096):
    m,b,r=newton(N,0.03,2.0,0.025,0.5,b); Mf,_=fine(m,b); cs.append(Mf*0.025/100); log(f'c_hat N={N} {cs[-1]:.10f} res={r:.1e}')
cR,ratio=rich(cs); R.append(dict(name='c_hat(a=0.5), p=2, sigma=0.03',value=cR,ratio=ratio,ref=0.57534404,tol=1e-8,N1024=cs[0]))
# 2) c15 = M alpha^2/crit^3, p=1.5, sigma=0.03, N=1024 PAD=4 (+N=2048)
b=np.load('audit/r3p15_sol_P1.5_al0.025_cr10_s0.03_N1024_pad4.npy'); c15=[]
for N in (1024,2048):
    m,b,r=newton(N,0.03,1.5,0.025,0.5,b); M=float(np.abs(m.field(b)).max()); c15.append(M*0.025**2/1000); log(f'c15 N={N} {c15[-1]:.8f} res={r:.1e}')
R.append(dict(name='c15, p=1.5, sigma=0.03 (N=2048 grid M)',value=c15[-1],ref=0.2149966,tol=5e-6,N1024=c15[0]))
# 3) alpha*, alpha_inf, a=0.5, p=1: r9_fold.py at N=1024,2048,4096 (subprocess, writes audit/r9_repro_fold.json)
subprocess.run([sys.executable,os.path.join(_D,'r9_fold.py'),'repro_fold','audit/r3ca_fold_a0.5_N1024_pad4_long.json','audit/r3ca_fold_b_a0.5_N1024_pad4_long.npy','0.5','1024,2048,4096'],check=True,stdout=open('audit/r9_repro_fold.log','w'),stderr=subprocess.STDOUT)
F=json.load(open('audit/r9_repro_fold.json'))['rows']; aS=[f['alpha_star'] for f in F]; aI=[f['alpha_inf'] for f in F]
s,rs=rich(aS); i,ri=rich(aI)
R.append(dict(name='alpha*/crit, a=0.5, p=1 (Richardson)',value=s/10,ratio=rs,ref=0.3546970682,tol=2e-9))
R.append(dict(name='alpha_inf/crit, a=0.5, p=1 (Richardson)',value=i/10,ratio=ri,ref=0.3547005376,tol=2e-9))
# 4) beta p=2 from 3 sigma (0.03, 0.015, 0.0075) at sigma/dx>=9.8 (N=2048/4096/8192)
b=np.load('audit/r3ca_b_a0.5_N2048_pad4.npy'); q=[]; S=[0.03,0.0212132034,0.015,0.0106066017,0.0075]; Nn=[2048,4096,4096,8192,8192]
for sg,N in zip(S,Nn):
    m,b,r=newton(N,sg,2.0,0.025,0.5,b); Mf,wxf=fine(m,b,8)
    if sg in (0.03,0.015,0.0075): q.append(np.log(wxf/Mf)); log(f'beta pt sigma={sg} N={N} wx/M={wxf/Mf:.4f} res={r:.1e}')
beta=1+np.polyfit(np.log([0.03,0.015,0.0075]),q,1)[0]
R.append(dict(name='beta p=2, fit over sigma=0.03,0.015,0.0075',value=float(beta),ref=0.3318,tol=0.005,note='v10 0.3318 used sigma down to 0.001875; r8 (7 sigma) 0.3309'))
for r in R: r['diff']=r['value']-r['ref']; r['ok']=bool(abs(r['diff'])<=r['tol'])
env=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,wall_s=time.time()-T0,
         sha256={f:hashlib.sha256(open(os.path.join(_D,f),'rb').read()).hexdigest()[:16] for f in ['r3_newton.py','r3n3_lin.py','clm_v6d.py','r9_fold.py','r8_scan.py','r9_reproduce.py'] if os.path.exists(os.path.join(_D,f))})
json.dump(dict(results=R,env=env),open('audit/r9_reproduce.json','w'),indent=1,default=float)
print('\n%-48s %-16s %-14s %-10s %s'%('quantity','recomputed','v10','diff','ok'))
for r in R: print('%-48s %-16.10g %-14.10g %+.2e %s'%(r['name'],r['value'],r['ref'],r['diff'],r['ok']))
print(json.dumps(env,indent=1))
