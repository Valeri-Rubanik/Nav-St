# copy of plot_W.py: only text strings translated to English (see make_figs.py)
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N=2048; x=np.linspace(-np.pi,np.pi,N,endpoint=False)
A=[0.25,0.5,0.75,0.9]; cols=['C0','C1','C2','C3']
fig,ax=plt.subplots(1,3,figsize=(17,5))
for a,c in zip(A,cols):
    W={}
    for al in [0.25,0.5]:
        w=np.load(f'wend5_ca_v5p2.0_N2048_al{al}_a{a}_dt0.0001.npy'); W[al]=al*w
    w1,w2=W[0.25],W[0.5]
    i=np.argmax(np.abs(w1)); im=np.argmin(w1); iM=np.argmax(w1)
    d=np.max(np.abs(w1-w2))/np.max(np.abs(w1))
    # half-width of max|W|
    m=np.abs(w1); above=m>0.5*m.max(); fwhm=above.sum()*2*np.pi/N
    print(f"a={a}: maxW={w1.max():.3f} at x={x[iM]:.4f}, minW={w1.min():.3f} at x={x[im]:.4f}, rel|W.25-W.5|={d:.2e}, FWHM(|W|)={fwhm:.4f}, mean={w1.mean():.2e}")
    ax[0].plot(x,w1,c,label=f'a={a}, α=0.25'); ax[0].plot(x,w2,c+'--',lw=1,label=f'a={a}, α=0.5')
    ax[1].plot(x,w1/np.max(np.abs(w1)),c,label=f'a={a}')
    ax[2].semilogy(x,np.abs(w1-w2)/np.max(np.abs(w1))+1e-12,c,label=f'a={a}')
ax[0].set_title('W(x)=α·ω(x) at the plateau, N=2048 (solid: α=0.25, dashed: α=0.5)'); ax[0].set_xlabel('x'); ax[0].legend(fontsize=7)
ax[1].set_title('W(x)/max|W| — shape comparison across a'); ax[1].set_xlabel('x'); ax[1].legend(fontsize=8)
ax[2].set_title('|W(α=0.25)−W(α=0.5)| / max|W|'); ax[2].set_xlabel('x'); ax[2].legend(fontsize=8)
for q in ax: q.grid(alpha=.3)
plt.tight_layout(); plt.savefig('W_profiles.png',dpi=110)
