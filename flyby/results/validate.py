import sys,glob,pickle; sys.path.insert(0,'/home/user/latdata/disc/code_frozen_copy')
from endtoend import *
np.set_printoptions(suppress=True,linewidth=160)
O='/home/user/latdata/fin/'; wk=np.load(D+'/store.npz')['weeks']; ld=lambda f: pickle.load(open(O+f,'rb'))
A=lambda R:np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau'],r['cluster']) for r in R]); ok=lambda a,b=70:(a[:,0]>b)&(a[:,1]>15)&(a[:,3]<40)
f=ld('full_flare42.pkl'); a=A(f['R']); print('flare42 full',len(a),'TS>70',(a[:,0]>70).sum(),'PASS',ok(a).sum()); print(a[ok(a)].round(1)); print('near:'); print(a[(a[:,0]>70)&(a[:,1]>8)&(a[:,3]<60)].round(1))
fl=f['flares']; T=np.linspace(0,18.37,800)
for r in np.array(f['R'],object)[ok(a)]:
    x=r['n0']+np.outer(T,r['w']); x/=np.linalg.norm(x,axis=1)[:,None]; c=x@fl[:,:3].T; h=np.flatnonzero(c.max(0)>np.cos(np.radians(.7))); print('passing fit touches flares',h,[fl[j,3:].round(3) for j in h],'w',np.linalg.norm(r['w']).round(3))
for p in (1,2):
    d=ld(f'flyby3{p}.pkl'); a=A(d['R']); M=np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in d['R']]); W=d['W']/len(d['true'])
    for b in (65,70,75,80):
        k=ok(a,b); n=M[k].any(0).sum(); n0=M[a[:,0]>b].any(0).sum(); print(f'flyby3{p} bar {b}: score-only {n0}, rule {n}, true>65 {(d["true"]>65).sum()}, N/ndot {W*n:.2e}, 99% limit {4.61/(W*n):.0f}')
for g in sorted(glob.glob(O+'null*.pkl')): a=A(ld(g.split('/')[-1])['R']); print(g[-11:-4],'max TS',a[:,0].max().round(1),'max TS passing r1,gof',a[ok(a,0),0].max().round(1) if ok(a,0).any() else None)
