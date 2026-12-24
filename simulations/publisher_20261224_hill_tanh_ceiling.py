"""Hill vs tanh on the 900 Coupling-Coherence runs: how the winner depends on the baseline, the ceiling and the unit of analysis."""
import json,sys
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit
R=json.load(open(sys.argv[1]))['results']
d=defaultdict(list)
for r in R: d[r['coupling']].append(r['final']['C'])
p=np.array(sorted(d)); y=np.array([np.mean(d[x]) for x in p]); s=np.array([np.std(d[x]) for x in p])
P=np.array([r['coupling'] for r in R]); Y=np.array([r['final']['C'] for r in R])
H=lambda p,k,h: np.where(p>0,np.maximum(p,1e-12)**k/(np.maximum(p,1e-12)**k+h**k),0.)
T=lambda p,g,c: np.tanh(g*np.log1p(p/c))
M={'forced 0..1':(lambda f:lambda p,a,b:f(p,a,b),[],[],[]),
 'free base, ceiling asympt. 1':(lambda f:lambda p,a,b,c0:c0+(1-c0)*f(p,a,b),[.33],[0],[.9]),
 'free base + free ceiling':(lambda f:lambda p,a,b,c0,c1:c0+(c1-c0)*f(p,a,b),[.33,.95],[0,.5],[.9,1.5])}
def best(f,x,yy,extra,starts):
    b=None
    for a0 in starts:
        for h in (.003,.015,.05,.2):
            try: q,_=curve_fit(f,x,yy,p0=[a0,h]+extra[0],bounds=([.01,1e-5]+extra[1],[30,5]+extra[2]),maxfev=40000)
            except Exception: continue
            rss=((yy-f(x,*q))**2).sum()
            if b is None or rss<b[0]: b=(rss,q)
    return b
print('runs',len(Y),'levels',len(p),'C(0)=%.3f'%y[0])
for lab,(x,yy) in {'45 level means':(p,y),'900 runs':(P,Y)}.items():
    for m,(w,a,b,c) in M.items():
        h=best(w(H),x,yy,(a,b,c),(.6,1,1.5)); t=best(w(T),x,yy,(a,b,c),(.3,.6,2))
        n=len(yy); k=2+len(a); A=lambda r:n*np.log(r/n)+2*k
        print('%-15s %-30s Hill k=%.3f RSS %.6f | tanh g=%.3f RSS %.6f | AIC(tanh)-AIC(Hill) = %+.2f'%(lab,m,h[1][0],h[0],t[1][0],t[0],A(t[0])-A(h[0])))
