import numpy as np, glob, re, ast, sys
al=0.25
def load(S,N,PD,dt='1e-4',T='12'):
    f=f"wend6_sg{S}_pad{PD}_T{T}_v5p2.0_N{N}_al0.25_a0.5_dt{float(dt)}.npy"
    return np.load(f)
def interp(w, NF):
    N=len(w); h=np.fft.rfft(w); b=np.zeros(NF//2+1,complex); b[:N//2]=h[:N//2]
    return np.fft.irfft(b,n=NF)*(NF/N)
def metrics(w):
    N=len(w); W=al*w; x=np.linspace(-np.pi,np.pi,N,endpoint=False); k=np.fft.fftfreq(N,1/N)
    Wx=np.fft.ifft(1j*k*np.fft.fft(W)).real
    M=np.abs(W).max(); i=np.argmax(np.abs(W))
    # fine interpolation, centred on x=pi (roll by N/2 so x=pi -> index 0 of shifted grid centre)
    NF=max(N*16,65536); Wf=interp(W,NF); xf=np.linspace(-np.pi,np.pi,NF,endpoint=False)
    Ws=np.roll(Wf,NF//2); xs=xf+np.pi   # xs in [0,2pi): xs=pi <-> original x=pi(=-pi)
    c=np.argmin(np.abs(xs-np.pi))
    def cross(level):
        s=Ws-level; idx=np.where(np.sign(s[:-1])!=np.sign(s[1:]))[0]
        xc=xs[idx]-s[idx]*(xs[idx+1]-xs[idx])/(s[idx+1]-s[idx])
        return xc[np.argmin(np.abs(xc-np.pi))]
    w50=abs(cross(0.5*M)-cross(-0.5*M)); w80=abs(cross(0.8*M)-cross(-0.8*M))
    kk=np.abs(k); mask=kk<N/3; kc=kk[mask].max(); band=mask&(kk>0.9*kc)
    q=np.abs(np.fft.fft(w)); q/=q.max()
    return dict(P=M, Wxmax=np.abs(Wx).max(), x_Wxmax=x[np.argmax(np.abs(Wx))], w50=w50, w80=w80, wold=M/np.abs(Wx).max(),
                xmax=abs(xf[np.argmax(np.abs(Wf))]), Pfine=np.abs(Wf).max(), tail=q[band].max())
def result(S,N,PD,dt='1e-4',T='12'):
    f=f"audit/sigma0_s{S}_N{N}_pad{PD}_dt{dt}_T{T}.txt"
    for line in open(f):
        if line.startswith('{'): return ast.literal_eval(line.replace('np.float64(','(')) 
if __name__=="__main__":
    for a in sys.argv[1:]:
        S,N,PD=a.split(','); w=load(S,N,PD); m=metrics(w); r=result(S,N,PD)
        print(S,N,PD, {k:(float(f'{v:.6g}')) for k,v in m.items()}, 'late',r['late_min'],r['late_max'],'wall',r['wall'])
