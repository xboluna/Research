import sys,pickle; sys.path.insert(0,'/home/user/latdata/disc/code_frozen_copy')
import numpy as np
np.set_printoptions(suppress=True,linewidth=160)
for n in ('full_flare42','flare43'):
    f=pickle.load(open(f'/home/user/latdata/fin/{n}.pkl','rb')); R=f['R']; fl=f['flares']; a=np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau']) for r in R])
    p=(a[:,0]>75)&(a[:,1]>30)&(a[:,3]<40); print(n,len(a),'TS>75',(a[:,0]>75).sum(),'path only',((a[:,0]>75)&(a[:,1]>30)).sum(),'timing only',((a[:,0]>75)&(a[:,3]<40)).sum(),'PASS',p.sum())
    print(a[p].round(1)); print('near:'); print(a[(a[:,0]>70)&(a[:,1]>15)&(a[:,3]<60)].round(1))
    T=np.linspace(0,18.37,800)
    for r in np.array(R,object)[p]:
        x=r['n0']+np.outer(T,r['w']); x/=np.linalg.norm(x,axis=1)[:,None]; h=np.flatnonzero((x@fl[:,:3].T).max(0)>np.cos(np.radians(.7))); print('touches',h,[fl[j,3:].round(3) for j in h],'w',np.linalg.norm(r['w']).round(3))
