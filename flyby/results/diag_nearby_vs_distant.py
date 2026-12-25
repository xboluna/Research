import sys; sys.path.insert(0,'/home/user/Research/flyby/flyby')
from response import *
np.set_printoptions(precision=2,suppress=True,linewidth=170)
z=np.load(D+'/store.npz'); st=z['start']; V=z['v']; B=z['b']; K=z['k']; ws=z['weeks']; X=np.load(D+'/expo.npy',mmap_mode='r'); Xt=np.array(X[ws].sum(0)); psf=PSF()
c=fits.open(D+'/fl16y.fit')[1].data; v=unit(c['RAJ2000'].astype(float),c['DEJ2000'].astype(float)); gb=90-np.degrees(hp.Rotator(coord=['C','G'])(*hp.vec2ang(v))[0])
def flux(E): x=np.log(E/c['Pivot_Energy']); ok=c['LP_Flux_Density']>0; return np.nan_to_num(np.where(ok,c['LP_Flux_Density']*np.exp(-np.clip(c['LP_Index']+c['LP_beta']*x,-5,20)*x),c['PL_Flux_Density']*np.exp(-c['PL_Index']*x)))
F=np.array([np.mean([flux(e) for e in np.geomspace(EB[i],EB[i+1],7)],0)*DE[i] for i in range(20)]).T
nm=np.array([str(x).strip() for x in c['ASSOC1']])
G={'nearby/Galactic':['Mkn 421','Mkn 501','1ES 1959+650','Mkn 180','1ES 2344+514','PKS 2155-304'],'hard, z>0.3 or unknown':['PG 1553+113','PKS 1424+240','3C 66A','PKS 0447-439','PG 1246+586','PKS 1424+240']}
import collections
def run(sel):
    global obs,bg,ex
    obs=np.zeros((20,4)); bg=obs.copy(); ex=obs.copy(); R=np.array([[np.degrees(np.interp(.9,psf.cum[k,psf.je(np.array(e))],psf.d)) for k in range(4)] for e in EC]).clip(.1,1.2)
    for j in sel:
        p=hp.query_disc(64,v[j],np.radians(3.2),inclusive=True); g=np.concatenate([np.arange(st[q],st[q+1]) for q in p]); s=np.degrees(np.linalg.norm(V[g]-v[j],axis=1)); r=R[B[g],K[g]]; m=s<r
        np.add.at(obs,(B[g][m],K[g][m]),1); a=(s>2)&(s<3); np.add.at(bg,(B[g][a],K[g][a]),1); ex+=.9*F[j][:,None]*Xt[hp.vec2pix(8,*v[j])]
    bg*=R**2/5.; S=obs-bg; er=np.sqrt(obs+bg*R**2/5.)
    for q in ((0,4),(4,8),(8,11),(11,14),(14,17),(17,20)):
        i=slice(*q); print('%.0f-%.0f GeV'%(EB[q[0]]/1e3,EB[q[1]]/1e3),S[i].sum(0)/ex[i].sum(0),'+-',np.sqrt((er[i]**2).sum(0))/ex[i].sum(0),'| all %.2f'%(S[i].sum()/ex[i].sum()),'|',z['norm'][i].mean(0))
for g,L in G.items():
    j=[int(np.flatnonzero(nm==x)[0]) for x in dict.fromkeys(L) if (nm==x).any()]; print(g,[nm[q] for q in j]); run(j)
