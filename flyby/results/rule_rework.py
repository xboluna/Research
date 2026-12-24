import sys,pickle; sys.path.insert(0,'/home/user/latdata/disc/code_frozen_copy')
from endtoend import *
np.set_printoptions(suppress=True,linewidth=160)
O='/home/user/latdata/fin/'; wk=np.load(D+'/store.npz')['weeks']; ld=lambda f: pickle.load(open(O+f,'rb'))
A=lambda R:np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau']) for r in R])
f=[A(ld(x)['R']) for x in ('full_flare42.pkl','flare41.pkl')]; F=[]
for p in (1,2):
    d=ld(f'flyby3{p}.pkl'); F.append((A(d['R']),np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in d['R']]),d['W']/len(d['true'])))
def show(nm,c):
    n=[M[c(a)&(a[:,0]>70)].any(0).sum() if (c(a)&(a[:,0]>70)).any() else 0 for a,M,W in F]; N=np.mean([k*W for k,(a,M,W) in zip(n,F)])
    print('%-28s flybys %s mean N/ndot %.2e limit %4.0f | flares42 full %d, flares41 audit %d'%(nm,n,N,4.61/max(N,1e-9),*[(c(a)&(a[:,0]>70)).sum() for a in f]))
for r1 in (15,20,25,30,35,40): 
    for g in (25,40): show(f'r1>{r1} gof<{g}',lambda x:(x[:,1]>r1)&(x[:,3]<g))
for r2 in (0,10,13,15,20,25): show(f'r1>15 r2>{r2} gof<40',lambda x:(x[:,1]>15)&(x[:,2]>r2)&(x[:,3]<40))
for r2 in (13,20): show(f'r1>25 r2>{r2} gof<60',lambda x:(x[:,1]>25)&(x[:,2]>r2)&(x[:,3]<60))
for a,M,W in F:
    k=(a[:,0]>70)&(a[:,1]>15)&(a[:,3]<40)&M.any(1); print('flybys passing committed rule: ts r1 r2 gof path tau'); print(a[k].round(1))
f42=f[0]; k=(f42[:,0]>70)&(f42[:,3]<40); print('gof<40 flare fits',k.sum(),'r1 quantiles',np.percentile(f42[k,1],[50,90,99,100]).round(1))
print('--- v2: TS>75 r1>30 gof<40')
v=lambda x:(x[:,0]>75)&(x[:,1]>30)&(x[:,3]<40)
n=[M[v(a)].any(0).sum() for a,M,W in F]; N=np.mean([k*W for k,(a,M,W) in zip(n,F)]); print('flybys',n,'mean N/ndot %.2e limit %.0f'%(N,4.61/N),'flares',[v(a).sum() for a in f])
