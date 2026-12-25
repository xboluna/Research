import sys; sys.path.insert(0,'/home/user/Research/flyby/flyby')
from response import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
z=np.load(D+'/store.npz'); norm=z['norm']; Im=np.load(D+'/bkg.npy',mmap_mode='r'); psf=PSF(); c=fits.open(D+'/fl16y.fit')[1].data
A=hp.nside2pixarea(NS_B); np12=hp.nside2npix(NS_B); th,ph=hp.pix2ang(NS_B,np.arange(np12)); rot=hp.Rotator(coord=['C','G']); tg,pg=rot(th,ph); l,b=np.degrees(pg)%360,90-np.degrees(tg)
h=fits.open(IRF+'share/fermitools/refdata/fermi/galdiffuse/gll_iem_v07.fits',memmap=True); hd,cube,en=h[0].header,h[0].data,np.array(h['ENERGIES'].data.field(0),float)
ix=np.rint((l-hd['CRVAL1'])/hd['CDELT1']+hd['CRPIX1']-1).astype(int)%hd['NAXIS1']; iy=np.clip(np.rint((b-hd['CRVAL2'])/hd['CDELT2']+hd['CRPIX2']-1).astype(int),0,hd['NAXIS2']-1)
sp=hp.ang2pix(NS_B,c['RAJ2000'].astype(float),c['DEJ2000'].astype(float),lonlat=True); hl=np.abs(b)>20
def job(i):
    e=EC[i]; j=np.clip(np.searchsorted(en,e)-1,0,len(en)-2); f=np.log(e/en[j])/np.log(en[j+1]/en[j]); g=np.exp(np.log(cube[j][iy,ix])*(1-f)+np.log(cube[j+1][iy,ix])*f)
    x=np.log(e/c['Pivot_Energy']); ok=c['LP_Flux_Density']>0; F=np.where(ok,c['LP_Flux_Density']*np.exp(-np.clip(c['LP_Index']+c['LP_beta']*x,-5,20)*x),c['PL_Flux_Density']*np.exp(-c['PL_Index']*x))
    s=np.bincount(sp,np.nan_to_num(F),np12)/A; out=[]
    for k in range(4):
        iso=np.loadtxt(IRF+f'share/fermitools/refdata/fermi/galdiffuse/iso_P8R3_SOURCE_V3_PSF{k}_v1.txt'); iv=np.exp(np.interp(np.log(e),np.log(iso[:,0]),np.log(iso[:,1])))
        out.append(((g+s)[hl].mean()+iv)/Im[i,k][hl].mean())
    return i,out,g[hl].mean(),s[hl].mean()
with ProcessPoolExecutor(3) as ex:
    print('E | true mean / stored-map mean by type (|b|>20) | fitted norm | norm corrected for it | gal, src share')
    for i,o,g,s in ex.map(job,[0,4,8,11,14,16,18,19]): print('%6.1f'%(EC[i]/1e3),np.array(o),norm[i],norm[i]/np.array(o),'%.2e %.2e'%(g,s))
