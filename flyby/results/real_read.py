import sys,pickle; sys.path.insert(0,'/home/user/Research/flyby/flyby')
import numpy as np
np.set_printoptions(suppress=True,linewidth=170)
R=pickle.load(open('/home/user/latdata/fin/real0.pkl','rb'))['R']
a=np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau'],r['cluster'],np.degrees(np.linalg.norm(np.cross(r['n0'],r['w'])))) for r in R])
h=a[:,0]>75; p=h&(a[:,1]>30)&(a[:,3]<40)
print('fits',len(a),'TS>75',h.sum(),'clusters',len(set(a[h,6])),'path only',(h&(a[:,1]>30)).sum(),'timing only',(h&(a[:,3]<40)).sum(),'PASS',p.sum(),'clusters',set(a[p,6]))
print('ts r1 r2 gof path tau cluster mu(deg/yr at t0)'); print(a[p].round(1))
print('near (gof<60,r1>15):'); print(a[h&(a[:,1]>15)&(a[:,3]<60)&~p].round(1))
print('top'); print(a[:8].round(1))
for i in np.flatnonzero(p): r=R[i]; print(i,r['n0'],r['w'],r['tau'],r['tier'])
