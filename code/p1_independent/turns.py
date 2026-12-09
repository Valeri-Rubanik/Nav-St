import numpy as np, json
out={}
for N in (1024,2048,4096):
    J=[r for r in json.load(open(f'loop_arc_N{N}_ds0.005.json')) if r['dir']<0]
    a=np.array([r['alpha'] for r in J]); n=np.array([r['n'] for r in J]); M=np.array([r['M'] for r in J])
    s=np.r_[0,np.cumsum(np.hypot(np.diff(a)/0.05,np.diff(n)/5))]
    ev=[]
    for name,y in (('n-turn',n),('alpha-fold',a)):
        for i in range(1,len(y)-1):
            if (y[i]-y[i-1])*(y[i+1]-y[i])<0:
                ss=s[i-1:i+2]; cy=np.polyfit(ss,y[i-1:i+2],2); s0=-cy[1]/(2*cy[0])
                ca=np.polyfit(ss,a[i-1:i+2],2); cM=np.polyfit(ss,M[i-1:i+2],2)
                ev.append(dict(type=name+('/max' if cy[0]<0 else '/min'),alpha=float(np.polyval(ca,s0)),M=float(np.polyval(cM,s0)),k=J[i]['k']))
    ev.sort(key=lambda e:e['k']); out[N]=ev
    print(N); [print('  k=%d %-15s alpha=%.5f M=%.4f'%(e['k'],e['type'],e['alpha'],e['M'])) for e in ev]
json.dump(out,open('loop_turns.json','w'),indent=1)
