import sys,pickle,warnings; sys.path.insert(0,'/home/user/Research/flyby/flyby'); warnings.filterwarnings('ignore')
from finalize import *
from astropy.table import Table
from astropy.time import Time
from collections import defaultdict
z=np.load(D+'/store.npz'); s=load_sky(None,0,False,None)
print('store keys',z.files,'yr range',s.yr.min(),s.yr.max())
R=pickle.load(open(D+'/fin/real0.pkl','rb'))['R']; seen=set(); B=[]
for r in R:
    if r['ts']<=75 or r['cluster'] in seen: continue
    seen.add(r['cluster']); mu,dr,al=expected(s,r['n0'],r['w'],r['tau'],.01); g=near(s,dr[al]); q=ts_track(s,r['n0'],r['w'],r['tau'],.01,tuple(a[g] for a in (s.yr,s.e,s.k,s.b,s.I,s.v)),parts=True); F,qq,mk=q[1:4]
    y=s.yr[g][mk].astype('f8'); v=s.v[g][mk]; p=F*qq/(1+F*qq); o=np.argsort(y); y,v,p=y[o],v[o],p[o]; k=p>.02; y,v,p=y[k],v[k],p[k]
    b=None
    for win in (.0003,.003,.02,.1,.5):                 # yr; densest window relative to background expectation of uniform arrival
        c=np.r_[0,np.cumsum(p)]; j=np.searchsorted(y,y+win); w=c[j]-c[:-1]; i=w.argmax(); e=max(p.sum()*win/(y[-1]-y[0]),1e-3); sc=w[i]*np.log(w[i]/e)-(w[i]-e)
        if b is None or sc>b[0]: m=slice(i,j[i]); c0=(v[m]*p[m][:,None]).sum(0); b=(sc,win,np.average(y[m],weights=p[m]),c0/np.linalg.norm(c0),w[i],p.sum())
    B.append((r['ts'],r['r1'],r['gof'],*b))
pickle.dump(B,open('/tmp/claude-0/s/755600686521/scratchpad/bursts.pkl','wb'))
t=Table.read(D+'/fl16y.fit',hdu=1); st=lambda c:np.array([(x.decode() if isinstance(x,bytes) else str(x)).strip() for x in t[c]]); vi=np.nan_to_num(np.array(t['Variability_Index'],float)); cl,nm=st('CLASS1'),st('ASSOC1'); ra,de=np.radians(np.array(t['RAJ2000'],float)),np.radians(np.array(t['DEJ2000'],float)); V=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
G=[]
for b in B:
    for g in G:
        if g[0][6]@b[6]>np.cos(np.radians(1)) and abs(g[0][5]-b[5])<max(.05,b[4],g[0][4]): g.append(b); break
    else: G.append([b])
print(len(B),'clusters ->',len(G),'distinct bursts'); G.sort(key=lambda g:-len(g))
print('n  bestTS  window(d)  t(yr)  RA Dec | arrived in window / total signal | nearest catalogued within 0.5 deg (sep, name, class, var index)')
for g in G:
    b=max(g,key=lambda x:x[0]); x=b[6]; d=np.degrees(np.arccos(np.clip(V@x,-1,1))); k=np.flatnonzero(d<.5); j=k[np.argmax(vi[k])] if len(k) else None
    print(len(g),round(b[0],1),round(b[4]*365.25,1),round(b[5],3),round(np.degrees(np.arctan2(x[1],x[0]))%360,2),round(np.degrees(np.arcsin(x[2])),2),'| %.1f / %.1f |'%(b[7],b[8]),(round(d[j],2),nm[j],cl[j],int(vi[j])) if j is not None else '-')
