import sys,pickle; sys.path.insert(0,'/home/user/Research/flyby/flyby')
from tracks import *
from endtoend import match
D='/home/user/latdata'; h=pickle.load(open(D+'/e_full.pkl','rb')); P=h['P']; t=h['true'][:,0]; f=h['found']; n=len(t); W=h['W']/n; T=temp(P[2])
Tr=np.array([temp(max(r[5],.01)) for r in h['R']]); ts=np.array([r[1] for r in h['R']]); print('e_full fits colder than .3 GeV:',(Tr<.3).sum(),' .3-.8:',((Tr>=.3)&(Tr<.8)).sum(),' coldest %.2f'%Tr.min())
weeks=np.load(D+'/store.npz')['weeks']; print('stored match reproduces:',np.allclose(match(P,h['R'],weeks),f)); f2=match(P,h['R'],weeks,rad=.5,frac=.5)
r=np.random.default_rng(0); ideal=4.30e-2
for nm,x in (('ceiling all',t),('ceiling T>1 GeV',np.where(T>1,t,0)),('ceiling T>3 GeV',np.where(T>3,t,0)),('blind',f),('blind, strict match .5deg/50%',f2)):
    k=(x>65).sum(); N=W*k; bs=W*r.poisson(k,20000); lo,hi=np.percentile(bs,[16,84]); print('%-30s n=%d N/ndot %.2e [%.2e,%.2e] ideal/this %.1f [%.1f-%.1f] lim99 %.0f lim95 %.0f'%(nm,k,N,lo,hi,ideal/N,ideal/hi,ideal/lo,4.61/N,3/N))
print('P(blind within 2x of ideal) from counting noise: %.3f'%(W*r.poisson((f>65).sum(),200000)>ideal/2).mean())
m=t>65
for a,b in ((0,1),(1,3),(3,8),(8,1e9)): g=m&(T>=a)&(T<b); print('T %g-%g: true>65 %d, blind>65 %d'%(a,b,g.sum(),(f[g]>65).sum()))
R=np.load(D+'/a_full.npy'); print('a_full shape',R.shape); tt=temp(R[:,9])
for c in range(3,7): print('col',c,'max by T bin',[round(float(R[(tt>=a)&(tt<b),c].max()),1) for a,b in ((0,.5),(.5,1),(1,3),(3,8),(8,1e9))])
