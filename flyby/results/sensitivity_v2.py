import sys,pickle; sys.path.insert(0,'/home/user/latdata/disc/code_frozen_copy')
from endtoend import *
from scipy.stats import poisson
np.set_printoptions(suppress=True,linewidth=160)
wk=np.load(D+'/store.npz')['weeks']; tot=[]
for p in (1,2,3):
    d=pickle.load(open(f'/home/user/latdata/fin/flyby3{p}.pkl','rb')); R=d['R']; a=np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau']) for r in R]); M=np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in R]); W=d['W']/len(d['true']); k=(a[:,0]>75)&(a[:,1]>30)&(a[:,3]<40); n=M[k].any(0).sum(); tot.append((n,W))
    print(f'flyby3{p}: injected {len(d["true"])} true>65 {(d["true"]>65).sum()} score>75 {M[a[:,0]>75].any(0).sum()} v2 {n}  W {W:.3e} N/ndot {W*n:.2e} 99% limit {4.61/(W*n):.0f} 95% {3/(W*n):.0f}; passing fits matching no injection {(~M[k].any(1)).sum()}')
    if p==3: print(a[k].round(1))
N=np.mean([n*W for n,W in tot]); print('mean of three %.2e limit %.0f'%(N,4.61/N))
