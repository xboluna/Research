"""Pooled limit from flybys injected at nominal response into the unscrambled sky (frozen rule)."""
import sys,os,pickle; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','flyby'))
from endtoend import *
from scipy.stats import chi2
wk=np.load(D+'/store.npz')['weeks']; k=0; Ws=[]; det=0
for s in (33,34,35,36):
    f=D+f'/realinj/tf{s}.pkl'
    if not os.path.exists(f): print(s,'not finished'); continue
    d=pickle.load(open(f,'rb')); R=d['R']; a=np.array([(r['ts'],r['r1'],r['gof']) for r in R]); M=np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in R]); W=d['W']/len(d['true']); p=(a[:,0]>75)&(a[:,1]>30)&(a[:,2]<40); n=M[p].any(0).sum(); k+=n; Ws.append(W)
    print(f'seed {s}: injected photons {d["n"].sum()}, true TS>65 {(d["true"]>65).sum()}, score only {M[a[:,0]>75].any(0).sum()}, pass {n}, unmatched passing {(~M[p].any(1)).sum()}, limit alone {4.61/(W*n):.0f}')
W=np.mean(Ws); m=len(Ws); lo,hi=chi2.ppf(.16,2*k)/2,chi2.ppf(.84,2*k+2)/2; f=lambda q,c=4.61:c/(W*q/m)
print(f'pooled {m} skies: {k} pass, N/ndot {W*k/m:.2e}, 99% limit {f(k):.0f} (counting 68%: {f(hi):.0f}-{f(lo):.0f}), 95% {f(k,3.):.0f}')
