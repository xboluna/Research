"""Systematics by reweighting the recovered injections (no new searches).
Emission x a: with d = sqrt(a) d0 and v = sqrt(a) v0 the observed track and flux are unchanged, so each recovery gets weight
a^3 f(sqrt(a) v0) / f(v0). Velocity law: weight f'(v)/f(v). f = isotropic Gaussian (sigma per axis) minus the Sun's motion."""
import sys,os,pickle; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','flyby'))
from endtoend import *
wk=np.load(D+'/store.npz')['weeks']; u=np.array([-.4830,.7347,.4765]); u/=np.linalg.norm(u); V=[]; Tn=[]; Ds=[]; Ws=[]
for s in (33,34,35,36):
    d=pickle.load(open(D+f'/realinj/tf{s}.pkl','rb')); P=d['P']; R=[r for r in d['R'] if r['ts']>75 and r['r1']>30 and r['gof']<40]
    i=np.flatnonzero(np.array([match(P,[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0 for r in R]).any(0)); V.append(P[1][i]*P[3][i][:,None]/KMS); Tn.append(temp(P[2][i])); Ds.append(P[3][i]); Ws.append(d['W']/len(d['true']))
V=np.concatenate(V); T=np.concatenate(Tn); d0=np.concatenate(Ds); W=np.mean(Ws)/4
f=lambda v,sun=232.,sg=156.: np.exp(-((v+sun*u)**2).sum(1)/(2*sg**2))/sg**3
base=f(V); print(len(V),'recovered; distance pc 16/50/84/max',np.percentile(d0,[16,50,84,100]).round(4),'T GeV at start',np.percentile(T,[0,16,50,84,100]).round(1),'speed',np.percentile(np.linalg.norm(V,axis=1),[16,50,84]).round(0))
def lim(nm,a=1.,sun=232.,sg=156.):
    w=a**3*f(np.sqrt(a)*V,sun,sg)/base; N=W*w.sum(); print('%-52s N/ndot %.2e  99%% limit %5.0f  (effective recoveries %.0f)'%(nm,N,4.61/N,w.sum()**2/(w**2).sum())); return 4.61/N
b=lim('baseline: Sun 232, dispersion 156/axis (270 3D)')
lim('exposure +10%',1.1); lim('exposure -10%',.9)
lim('emission +29% (2018 paper aggressive)',.45/.35); lim('emission -29% (2018 paper conservative)',.25/.35)
lim('Sun 220',1.,220.); lim('Sun 250 (2018 baseline)',1.,250.)
lim('slow: Sun 100, 150 3D dispersion',1.,100.,150/3**.5); lim('fast: Sun 300, 350 3D dispersion',1.,300.,350/3**.5)
hi=lim('all aggressive (as 2018 Table 1)',.45/.35,100.,150/3**.5); lo=lim('all conservative (as 2018 Table 1)',.25/.35,300.,350/3**.5)
r=np.random.default_rng(0); w=(r.poisson(1,(20000,len(V))).sum(1)); print('counting only 68%%: %.0f-%.0f'%tuple(np.percentile(4.61/(W*w),[16,84])))
