"""r8 S1: sigma-scan of beta for p=2 / p=1.5 (a=0.5, alpha=0.025) by Newton continuation in sigma. usage: r8_scan.py P init.npy tag [convN_sigma]"""
import numpy as np, json, sys, time, scipy.fft as sf
import r3_newton as rn, r3n3_lin as L
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
P=float(sys.argv[1]); b=np.load(sys.argv[2]); tag=sys.argv[3]
seq=[0.03*2**(-k/2) for k in range(7)]; seq[2]=0.015; seq[4]=0.0075; seq[6]=0.00375
def Nfor(s):
    n=1024
    while 2*np.pi/n*8>s: n*=2
    return n
def prof(m,b):
    N=m.N; oh=m.b2oh(b); irf=lambda X,n=N: sf.irfft(X,n=n)
    big=np.zeros(m.NM//2+1,complex); big[:N//2]=oh[:N//2]; wf=irf(big,m.NM)*m.PAD
    aw=irf(sf.rfft(np.abs(wf))[:N//2+1]/m.PAD*m.Gh)
    kk=np.arange(1,m.K+1); xg=np.linspace(0,np.pi,8*N//2+1)
    wx=max(float(np.abs(np.cos(np.outer(c,kk))@(kk*b)).max()) for c in np.array_split(xg,64))
    x=-np.pi+2*np.pi*np.arange(N)/N; i0=N//2; yy=np.abs(x[i0:])
    M=float(np.abs(m.field(b)).max())
    return dict(M=M,wxmax=wx,L=M/wx,L_over_dx=M/wx/(2*np.pi/N),aw_s_crit=float(np.interp(m.sigma,yy,aw[i0:])/10),aw0_crit=float(aw[i0]/10),sig_over_dx=m.sigma/(2*np.pi/N),tail=float(np.abs(b[int(.8*len(b)):]).max()/np.abs(b).max()))
def solve(b,s,N):
    m=L.LinModel(N,4,s,nu0=1e-3,alpha=0.025,a=0.5,crit=10.0,delta=2.0,P=P); b=rn.resize(b,m.K); t=time.time()
    b,r,h,_=rn.newton(m,b,tol_rel=1e-10,maxit=40,verbose=False)
    rec=dict(p=P,sigma=s,N=N,res=float(r),its=len(h),lam_last=h[-1]['lam'] if h else None,sec=time.time()-t,**prof(m,b)); rec['conv']=bool(r<1e-8)
    log(json.dumps(rec)); return b,rec
out=dict(rows=[]); OUT=f'audit/r8_{tag}.json'
for s in seq:
    b,rec=solve(b,s,Nfor(s)); out['rows'].append(rec); np.save(f'audit/r8_b_{tag}_s{s:.6g}_N{Nfor(s)}.npy',b)
    if abs(s-0.015)<1e-9:
        _,rc=solve(b,s,2*Nfor(s)); rc['convcheck']=True; out['rows'].append(rc)
    json.dump(out,open(OUT,'w'),indent=1)
log('done')
