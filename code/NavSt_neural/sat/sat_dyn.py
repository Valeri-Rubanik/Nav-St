# short time dynamics from A*sin x (BDF, analytic Jacobian), N=1024. usage: sat_dyn.py kern alpha S(or inf) [A] [T]
from satmodel import *
from scipy.integrate import solve_ivp
kern=sys.argv[1]; al=float(sys.argv[2]); S=None if sys.argv[3]=='inf' else float(sys.argv[3]); A=float(sys.argv[4]) if len(sys.argv)>4 else 1.0; T=float(sys.argv[5]) if len(sys.argv)>5 else 30.0
N=int(os.environ.get('NN','1024')); br=SBr(N,0.5,kern,S); K=br.K; br.m.alpha=al
b0=np.zeros(K); b0[0]=A
rec=[]; t0=time.time()
LAST=[0.0,0.0]
import signal
class Wall(Exception): pass
def _h(*a): raise Wall()
signal.signal(signal.SIGALRM,_h); signal.alarm(int(os.environ.get('WALL','900')))
def f(t,b):
    LAST[0]=t; LAST[1]=br.M(b) if np.random.rand()<0.05 else LAST[1]; return br.F(b,al)
def jac(t,b): return br.J(b,al)
MCAP=float(os.environ.get('MCAP','2e4'))
def ev(t,b): return MCAP-br.M(b)
ev.terminal=True
ts=np.linspace(0,T,61)
try:
    sol=solve_ivp(f,(0,T),b0,method='BDF',jac=jac,t_eval=ts,events=ev,rtol=1e-6,atol=1e-8)
except Wall:
    out=dict(kern=kern,alpha=al,S=S,A=A,N=N,status='walltime',t_last=LAST[0],M_last_sampled=LAST[1],sec=round(time.time()-t0))
    json.dump(out,open(f"dyn_{kern}_al{al:g}_S{sys.argv[3]}_A{A:g}_N{N}.json",'w'),indent=1); log(out); sys.exit()
Ms=[br.M(sol.y[:,i]) for i in range(sol.y.shape[1])]
out=dict(kern=kern,alpha=al,S=S,A=A,N=N,status=int(sol.status),msg=sol.message,t_end=float(sol.t[-1]) if len(sol.t) else 0.0,
         t_event=[float(x) for x in sol.t_events[0]] if sol.t_events else [],M_t=[[float(t),float(M)] for t,M in zip(sol.t,Ms)],sec=round(time.time()-t0))
if len(sol.t):
    bl=sol.y[:,-1]; out['M_end']=float(Ms[-1]); out['dMdt_end_rel']=float((Ms[-1]-Ms[-2])/(sol.t[-1]-sol.t[-2])/Ms[-1]) if len(Ms)>1 else None
fn=f"dyn_{kern}_al{al:g}_S{sys.argv[3]}_A{A:g}_N{N}.json"; json.dump(out,open(fn,'w'),indent=1)
log({k:v for k,v in out.items() if k!='M_t'})
