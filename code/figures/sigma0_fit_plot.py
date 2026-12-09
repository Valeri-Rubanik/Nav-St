import numpy as np, os, sys, json
import sigma0_analyze as A
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
# best (finest) run per sigma, and the coarser companion
runs={0.03:[(2048,4),(4096,4)],0.015:[(2048,4),(4096,4)],0.0075:[(4096,4),(8192,4)],0.00375:[(8192,4),(16384,4)],0.001875:[(16384,4),(16384,8)]}
rows=[]; best={}
for S,lst in runs.items():
    for N,PD in lst:
        try: w=A.load(S,N,PD); r=A.result(S,N,PD)
        except Exception as e: continue
        m=A.metrics(w); m.update(S=S,N=N,PAD=PD,wall=r['wall'],late=(r['late_max']-r['late_min']),nan=r['nan_t'],tail_end=r['tail_end'])
        rows.append(m); best[S]=(m,w)
for m in rows: print("sig=%-8g N=%-6d PAD=%d P=%.4f maxWx=%.1f w_old=%.5f w50=%.5f w80=%.4f |x_max|=%.4f tail=%.2g late_spread=%.1e wall=%.0fs"%(m['S'],m['N'],m['PAD'],m['P'],m['Wxmax'],m['wold'],m['w50'],m['w80'],m['xmax'],m['tail'],m['late'],m['wall']))
S=np.array(sorted(best)); P=np.array([best[s][0]['P'] for s in S]); Wx=np.array([best[s][0]['Wxmax'] for s in S]); wo=np.array([best[s][0]['wold'] for s in S]); w50=np.array([best[s][0]['w50'] for s in S])
print("\nsigma:",S); print("P:",P)
def linfit(x,y):
    Aa=np.c_[np.ones_like(x),x]; c,res,_,_=np.linalg.lstsq(Aa,y,rcond=None); r=y-Aa@c; dof=max(len(x)-2,1)
    cov=np.linalg.inv(Aa.T@Aa)*(r@r)/dof; return c,np.sqrt(np.diag(cov))
def powfit(x,y):   # y = P0 + b x^q, profile over q
    qs=np.linspace(0.2,3,28001); best=None
    for q in qs:
        Aa=np.c_[np.ones_like(x),x**q]; c=np.linalg.lstsq(Aa,y,rcond=None)[0]; e=np.sum((y-Aa@c)**2)
        if best is None or e<best[0]: best=(e,q,c)
    return best
out={}
c,e=linfit(S,P); print("linear all: P0=%.4f±%.4f slope=%.2f±%.2f"%(c[0],e[0],c[1],e[1])); out['lin_all']=c[0]
c,e=linfit(S[:3],P[:3]); print("linear 3 smallest: P0=%.4f±%.4f slope=%.2f"%(c[0],e[0],c[1])); out['lin3']=c[0]
c2,e2=linfit(S[:2],P[:2]); print("linear 2 smallest: P0=%.4f slope=%.2f"%(c2[0],c2[1])); out['lin2']=c2[0]
for i in range(len(S)-1):
    c2,_=linfit(S[i:i+2],P[i:i+2]); print("linear through sigma=%g,%g: P0=%.4f"%(S[i],S[i+1],c2[0]))
Aq=np.c_[np.ones(len(S)),S,S**2]
for n in [3,4,len(S)]:
    cq=np.linalg.lstsq(Aq[:n],P[:n],rcond=None)[0]; print("quadratic P0+b s+c s^2 on %d smallest: P0=%.4f b=%.2f c=%.1f"%(n,cq[0],cq[1],cq[2]))
for lab,idx in [('all',slice(None)),('3 smallest',slice(0,3)),('4 smallest',slice(0,4)),('points 2-4',slice(1,4)),('points 3-5',slice(2,5))]:
    xs,ys=S[idx],P[idx]
    if len(xs)<3: continue
    e_,q,cc=powfit(xs,ys); print("pow fit %-24s: P0=%.4f b=%.3f q=%.3f rss=%.2e (n=%d)"%(lab,cc[0],cc[1],q,e_,len(xs))); out['pow_'+lab]=(cc[0],q)
# successive-ratio estimate
d=np.diff(P); print("successive dP:",d, " ratios:",d[1:]/d[:-1] if len(d)>1 else None)
print("local q from ratios:", np.log2(d[1:]/d[:-1]) if len(d)>1 else None)
if len(d)>1:
    rr=d[0]/d[1]; print("Aitken from 3 smallest: P0=%.4f"%(P[0]-d[0]**2/(d[1]-d[0])))
# power laws
for name,y,sgn in [('maxWx',Wx,-1),('w_old=maxW/maxWx',wo,1),('w50',w50,1)]:
    Aa=np.c_[np.ones_like(S),np.log(S)]; c=np.linalg.lstsq(Aa,np.log(y),rcond=None)[0]; r=np.log(y)-Aa@c
    se=np.sqrt(np.linalg.inv(Aa.T@Aa)[1,1]*(r@r)/max(len(S)-2,1))
    loc=np.diff(np.log(y))/np.diff(np.log(S))
    print("%s ~ sigma^%.4f ± %.4f ; local exponents %s"%(name,c[1],se,np.round(loc,4)))
# cusp exponent near x=pi for the smallest sigmas
ss=np.geomspace(0.002,0.1,12)
for s0 in S[:3]:
    W=0.25*best[s0][1]; NF=262144; Wf=A.interp(W,NF)
    v=np.array([Wf[int(round((2*np.pi-s)/(2*np.pi)*NF))%NF] for s in ss])
    loc=np.diff(np.log(v))/np.diff(np.log(ss)); print("sigma=%g W(pi-s) local exponent at s=%s: %s"%(s0,np.round(np.sqrt(ss[1:]*ss[:-1]),4),np.round(loc,3)))
# profile convergence on |x|<2.8
NF=65536; xf=np.linspace(-np.pi,np.pi,NF,endpoint=False); reg=np.abs(xf)<2.8
Wi={s:A.interp(0.25*best[s][1],NF) for s in S}
for s1,s2 in zip(S[1:],S[:-1]):
    d_=np.abs(Wi[s1]-Wi[s2])[reg].max()/np.abs(Wi[s2]).max()
    d2=np.abs(Wi[s1]-Wi[s2])[np.abs(xf)<2.0].max()/np.abs(Wi[s2]).max()
    print("sigma %g vs %g: max|dW|/max|W| on |x|<2.8 = %.3e ; on |x|<2.0 = %.3e"%(s1,s2,d_,d2))
# PLOT
fig=plt.figure(figsize=(14,6)); gs=fig.add_gridspec(2,2,width_ratios=[1.3,1])
ax=fig.add_subplot(gs[:,0]); cols=plt.cm.viridis(np.linspace(0,0.9,len(S)))
axin=ax.inset_axes([0.07,0.55,0.38,0.4])
for s,cl in zip(S[::-1],cols):
    W=Wi[s]; ax.plot(xf,W,color=cl,lw=1.2,label=r"$\sigma$=%g (N=%d)"%(s,best[s][0]['N']))
    xs_=np.r_[xf,xf+2*np.pi]; Ws_=np.r_[W,W]; sel=(xs_>2.9)&(xs_<3.38); axin.plot(xs_[sel],Ws_[sel],color=cl,lw=1.2)
axin.axvline(np.pi,color='k',lw=0.5,ls=':'); axin.set_title(r"zoom near $x=\pi$",fontsize=8); axin.tick_params(labelsize=7)
ax.set_xlabel('x'); ax.set_ylabel(r'$W=\alpha w$'); ax.legend(loc='lower right',fontsize=8); ax.set_title(r'Stationary profiles, a=0.5, $\alpha$=0.25, PAD=4'); ax.grid(alpha=.3)
ax2=fig.add_subplot(gs[0,1]); ax2.plot(S,P,'o-',label='runs')
e_,q,cc=powfit(S,P); sg=np.linspace(0,S.max()*1.05,200); ax2.plot(sg,cc[0]+cc[1]*sg**q,'--',label=r'$P_0+b\sigma^q$: $P_0$=%.3f, q=%.2f'%(cc[0],q))
ax2.set_xlabel(r'$\sigma$'); ax2.set_ylabel(r'$P=\max|W|$'); ax2.legend(fontsize=8); ax2.grid(alpha=.3); ax2.set_xlim(left=0)
ax3=fig.add_subplot(gs[1,1]); ax3.loglog(S,Wx,'s-',label=r'$\max|W_x|$')
c=np.polyfit(np.log(S),np.log(Wx),1); ax3.loglog(S,np.exp(np.polyval(c,np.log(S))),'k:',label=r'$\propto\sigma^{%.3f}$'%c[0])
ax3b=ax3.twinx(); ax3b.loglog(S,wo,'^-',color='C3',label=r'width $\max|W|/\max|W_x|$'); ax3b.set_ylabel('front width',color='C3')
ax3.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax3.set_xticks(S); ax3.set_xticklabels(['%g'%v for v in S],fontsize=7); ax3.set_xlabel(r'$\sigma$'); ax3.set_ylabel(r'$\max|W_x|$'); h1,l1=ax3.get_legend_handles_labels(); h2,l2=ax3b.get_legend_handles_labels(); ax3.legend(h1+h2,l1+l2,fontsize=8,loc='upper right'); ax3.grid(alpha=.3,which='both')
fig.tight_layout(); fig.savefig('audit/sigma0.png',dpi=130); print('saved audit/sigma0.png')
