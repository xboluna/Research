"""Efficiency of the frozen rule for the flyby-33 population: scrambled sky against unscrambled sky, and the final limits."""
import sys,os,pickle; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','flyby'))
from endtoend import *
from scipy.stats import chi2
wk=np.load(D+'/store.npz')['weeks']; got={}
for nm,f in (('scrambled','/fin/flyby33.pkl'),('unscrambled','/realinj/f33.pkl')):
    d=pickle.load(open(D+f,'rb')); R=d['R']; a=np.array([(r['ts'],r['r1'],r['gof']) for r in R]); M=np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in R]); W=d['W']/len(d['true'])
    k=(a[:,0]>75)&(a[:,1]>30)&(a[:,2]<40); hit=M[k].any(0); n=hit.sum(); got[nm]=set(np.flatnonzero(hit)); lo,hi=chi2.ppf(.16,2*n)/2,chi2.ppf(.84,2*n+2)/2
    print(f'{nm}: injections passing {n} (68% {lo:.1f}-{hi:.1f}), score>75 only {M[a[:,0]>75].any(0).sum()}, unmatched passing fits {(~M[k].any(1)).sum()}, W {W:.4e}, N/ndot {W*n:.2e}, limit 99% {4.61/(W*n):.0f} (eff range {4.61/(W*hi):.0f}-{4.61/(W*lo):.0f}), 95% {3/(W*n):.0f}')
    P0=d['P']; print('  P check',np.asarray(P0[2])[:3])
print('lost in unscrambled',sorted(got['scrambled']-got['unscrambled']),'gained',sorted(got['unscrambled']-got['scrambled']))
