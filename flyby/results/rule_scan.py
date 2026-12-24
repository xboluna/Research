import sys,glob,pickle; sys.path.insert(0,'/home/user/latdata/disc/code_frozen_copy')
from endtoend import *
O='/home/user/latdata/fin/'; wk=np.load(D+'/store.npz')['weeks']; ld=lambda f: pickle.load(open(O+f,'rb'))
pair=sys.argv[1]; d=ld(f'flyby3{pair}.pkl'); f=ld(f'flare4{pair}.pkl'); R,Rf=d['R'],f['R']
A=lambda R:np.array([(r['ts'],r['r1'],r['r2'],r['gof'],r['path'],r['tau']) for r in R]); a,b=A(R),A(Rf)
M=np.array([match(d['P'],[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in R]); true=d['true']; W=d['W']/len(true)
fl=f['flares']; T=np.linspace(0,18.37,800); H=[]
for r in Rf: x=r['n0']+np.outer(T,r['w']); x/=np.linalg.norm(x,axis=1)[:,None]; H.append((x@fl[:,:3].T).max(0)>np.cos(np.radians(.7)))
H=np.array(H); N=[ld(g.split('/')[-1]) for g in sorted(glob.glob(O+'null*.pkl'))]
print('true>65',(true>65).sum(),'W',W,'flare fits',len(Rf),'null max',[round(max(r['ts'] for r in n['R']),1) for n in N])
def show(nm,c,bar=65):
    x=c(a)&(a[:,0]>bar); y=c(b)&(b[:,0]>bar); k=M[x].any(0).sum() if x.any() else 0
    print('%-26s bar %d flybys %2d N/ndot %.2e unmatched %2d | flare cands %3d (touch %3d)'%(nm,bar,k,W*k,(~M[x].any(1)).sum() if x.any() else 0,y.sum(),H[y].any(0).sum() if y.any() else 0))
show('none',lambda x:x[:,0]>0); show('none',lambda x:x[:,0]>0,70)
for r1 in (0,10,15,20,25):
    for g in (30,35,40,50,60): show(f'r1>{r1} gof<{g}',lambda x:(x[:,1]>r1)&(x[:,3]<g))
for r1 in (10,15,20):
    for g in (30,40,50): show(f'r1>{r1} gof<{g}',lambda x:(x[:,1]>r1)&(x[:,3]<g),70)
for r1 in (.1,.2,.3):
    for g in (.1,.15,.2): show(f'r1/TS>{r1} gof<20+{g}TS',lambda x:(x[:,1]>r1*x[:,0])&(x[:,3]<20+g*(x[:,0]-65)))
print('found flybys: best fit per injection (true TS, ts, r1, r2, gof, path)')
for j in np.flatnonzero(M[a[:,0]>65].any(0)):
    i=[i for i in np.flatnonzero(M[:,j]) if a[i,0]>65]; g=min(i,key=lambda i:a[i,3]); print(j,round(true[j],1),a[g].round(1),'n',len(i),'top',a[i[0]].round(1)[:4])
print('flare leaks nearest cut (gof<60,r1>5):'); print(b[(b[:,0]>65)&(b[:,3]<60)&(b[:,1]>5)].round(1))
