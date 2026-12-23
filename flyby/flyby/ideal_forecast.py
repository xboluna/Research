"""Population Monte Carlo: which evaporating PBHs could Fermi-LAT detect, and how do they move?
Order-of-magnitude forecast: isotropic high-latitude background, uniform exposure, ideal matched track filter.
Local steady state: dn/dtau = ndot (uniform in remaining lifetime) for tau << t_universe."""
import numpy as np, sys
AEFF=np.loadtxt('/home/user/Research/BHRad/Modelling/EffectiveAreas/LAT.dat')
YR=3.156e7; PC=3.0857e18
E=np.geomspace(0.1,1000,81); Ec=np.sqrt(E[1:]*E[:-1]); dE=np.diff(E)
A=np.interp(np.log(Ec),np.log(AEFF[:,0]),AEFF[:,1])
DUTY=0.15                                    # 2.4 sr / 4pi x ~0.8 livetime
psf=np.radians(np.hypot(0.8*Ec**-0.8,0.1))   # ~68% containment
bkg_I=1.5e-5*1.3/0.1*(Ec/0.1)**-2.3          # ph/cm2/s/sr/GeV, IGRB + high-lat Galactic, ~1.5e-5 >0.1 GeV
def mass(tau): return 1e10*(tau/407)**(1/3)
def spec(M):                                 # Ukwatta+16 parametrisation, as in website/src/lib/physics.ts
    x=Ec/(1.058e13/M)[...,None]; th=.5*(1+np.tanh(10*(x-.3)))
    fr=6.339e23*x**-1.5*(1-th)+1.1367e24*np.exp(-np.minimum(x,500))*th/(x*(x+1))
    ly=np.log(np.maximum(x,1e-9)); F=np.where(x<=2,1,np.exp(-.0962-1.982*(ly-1.908)*(1+np.tanh(20*(ly-1.908)))))
    return fr+1.13e19*x**6/(np.expm1(np.clip(x,1e-9,500))*F)
def run(Tmin=0.3,years=18.,TSmin=50.,n=150000,nt=24,seed=0,rmax=0.15):
    r=np.random.default_rng(seed)
    taumax=407*((1.058e13/Tmin)/1e10)**3/YR; lt0,lt1=-1.,np.log10(taumax)
    tau=10**r.uniform(lt0,lt1,n)                               # yr at mission start
    v=r.normal(0,156,(n,3)); v[:,1]-=232; v*=1e5*YR/PC         # pc/yr, halo minus Sun
    Rmax=rmax                                                  # pc; importance-sample r uniformly
    rr=Rmax*r.random(n); u=r.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1)[:,None]
    w=tau*np.log(10)*(lt1-lt0)*4*np.pi*rr**2*Rmax/n            # expected count per unit ndot
    t=(np.arange(nt)+.5)*years/nt; dt=years/nt
    X=(u*rr[:,None])[:,None]+v[:,None]*t[None,:,None]; d=np.linalg.norm(X,axis=2)
    rem=tau[:,None]-t; alive=rem>0
    S=np.zeros((n,len(Ec))); B=np.zeros_like(S); C=np.zeros((n,nt))
    for k in range(nt):
        s=spec(mass(np.maximum(rem[:,k],1e-3)*YR))*A*dE*DUTY*dt*YR*.68/(4*np.pi*(d[:,k,None]*PC)**2)*alive[:,k,None]
        S+=s; C[:,k]=s.sum(1); B+=(bkg_I*np.pi*psf**2*A*dE*DUTY*dt*YR)*alive[:,k,None]
    B=np.maximum(B,1e-12); TS=2*((S+B)*np.log1p(S/B)-S).sum(1)
    det=(TS>TSmin)&(S.sum(1)>10)
    om=np.degrees(np.linalg.norm(np.cross(X,v[:,None]),axis=2)/d**2)   # deg/yr
    om=np.where(alive,om,np.nan)
    with np.errstate(all='ignore'):
        geo=np.where(alive,1/d**2,np.nan); gv=np.nanmax(geo,1)/np.nanmin(geo,1)
        intr=((tau)/np.maximum(tau-np.minimum(years,tau*.99),1e-9))**.533
        omed=np.nanmedian(om,1); inwin=(np.nanmin(om,1)>=.25)&(np.nanmax(om,1)<=.8)
    # deviation of true path from uniform-rate great-circle motion (all paths are planar)
    nh=np.cross(X[:,0],v); nh/=np.linalg.norm(nh,axis=1)[:,None]; e1=X[:,0]/d[:,0,None]; e2=np.cross(nh,e1)
    ph=np.unwrap(np.arctan2((X*e2[:,None]).sum(2),(X*e1[:,None]).sum(2)),axis=1); al=alive.astype(float); sw=np.maximum(al.sum(1),1)
    tm=(al*t).sum(1)/sw; pm=(al*ph).sum(1)/sw; sl=(al*(t-tm[:,None])*(ph-pm[:,None])).sum(1)/np.maximum((al*(t-tm[:,None])**2).sum(1),1e-12)
    dev=np.degrees(np.max(np.abs(al*(ph-pm[:,None]-sl[:,None]*(t-tm[:,None]))),axis=1))
    return dict(dev=dev,w=w,det=det,om=omed,win=inwin,gv=gv,intr=intr,tau=tau,d=np.min(np.where(alive,d,9),1),T=1.058e4/mass(tau*YR)*1e9,N=S.sum(1),TS=TS,edge=rr>.95*Rmax)
def wq(x,w,q): i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(np.array(q)*c[-1],c,x[i])
if __name__=='__main__':
    for kw in [dict(),dict(TSmin=25),dict(TSmin=100),dict(Tmin=1.),dict(Tmin=10.),dict(years=10.),dict(years=4.,Tmin=10.)]:
        o=run(**kw); m=o['det']; w=o['w'][m]; W=w.sum(); f=lambda c:(w*c[m]).sum()/W; q=lambda k:np.round(wq(o[k][m],w,[.16,.5,.84]),4)
        print(kw,f"n={m.sum()} ESS={W**2/(w**2).sum():.0f} edge={f(o['edge']):.3f} N/ndot={W:.2e} lim95={3/W:.0f} lim99={4.6/W:.0f}")
        print('  speed',q('om'),'always .25-.8: %.2f  med<.25: %.2f  med>.8: %.2f'%(f(o['win']),f(o['om']<.25),f(o['om']>.8)))
        print('  dmin pc',q('d'),'geom swing',q('gv'),'>2: %.2f  >1.2: %.2f'%(f(o['gv']>2),f(o['gv']>1.2)),' path nonuniformity>1deg: %.2f'%f(o['dev']>1),' intrinsic>1.5x: %.2f'%f(o['intr']>1.5),' tau yr',q('tau'),flush=True)
