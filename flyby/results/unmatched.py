"""What are passing fits that match no single injected flyby? Compare each with injected tracks and with the real-sky fits."""
import sys,os,pickle; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','flyby'))
from endtoend import *
z=np.load(D+'/store.npz'); wk=z['weeks']; T=WT[wk][::4]
def tr(n0,w): x=n0+np.outer(T,w); return x/np.linalg.norm(x,axis=1)[:,None]
real=pickle.load(open(D+'/fin/real0.pkl','rb'))['R']
for s in (33,34,35,36):
    f=D+f'/realinj/tf{s}.pkl'
    if not os.path.exists(f): continue
    d=pickle.load(open(f,'rb')); P=d['P']; X=[tr(P[0][i],P[1][i]) for i in range(len(P[2]))]
    for r in d['R']:
        if not (r['ts']>75 and r['r1']>30 and r['gof']<40) or (match(P,[(0,1.,0,r['n0'],r['w'],r['tau'])],wk)>0).any(): continue
        x=tr(r['n0'],r['w']); al=T<r['tau']; h=[]
        for i in range(len(X)):
            ok=al&(T<P[2][i]); 
            if ok.any():
                sep=np.degrees(np.arccos(np.clip((x*X[i]).sum(1),-1,1))); fr=(sep[ok]<.7).sum()/al.sum()
                if fr>0: h.append((round(float(fr),3),i,int(d['n'][i]),round(float(d['true'][i]),1)))
        h.sort(key=lambda q:-q[1-1]*q[2]); rr=max((((x*tr(q['n0'],q['w'])).sum(1)>np.cos(np.radians(.7)))[al].mean()) for q in real)
        print(s,'ts %.0f r1 %.0f gof %.0f cluster %d tau %.1f'%(r['ts'],r['r1'],r['gof'],r['cluster'],r['tau']),'| injected overlaps (frac of fit, id, photons, true TS)',h[:3],'| best overlap with a real-sky fit %.2f'%rr)
