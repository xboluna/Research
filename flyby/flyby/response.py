"""LAT response: PSF, effective area, weekly exposure, and the static-sky background intensity."""
import glob, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, healpy as hp
from astropy.io import fits
D = os.environ.get('LATDATA', '/home/user/latdata'); IRF = D + '/irf/'
W0, WEEK, T0 = 9, 604800., 239557417.          # mission week numbering; T0 = MET 2008-08-04
YR = 3.15576e7
EB = np.geomspace(1e3, 5e5, 21); EC = np.sqrt(EB[1:] * EB[:-1]); DE = np.diff(EB)   # MeV
NS_X, NS_B = 8, 256
CB = np.linspace(.2, 1, 33); CC = .5 * (CB[1:] + CB[:-1])

def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)

def aeff():                                    # cm2 [k, ebin, cosbin]
    out = np.zeros((4, len(EC), len(CC)))
    with fits.open(IRF + 'aeff_P8R3_SOURCE_V3_PSF.fits') as h:
        for k in range(4):
            r = h[f'EFFECTIVE AREA_PSF{k}'].data[0]
            le = .5 * np.log(r['ENERG_LO'] * r['ENERG_HI']); lc = .5 * (r['CTHETA_LO'] + r['CTHETA_HI'])
            a = r['EFFAREA'].reshape(len(lc), len(le)) * 1e4
            tmp = np.array([np.interp(np.log(EC), le, x) for x in a])
            out[k] = np.array([np.interp(CC, lc, tmp[:, i]) for i in range(len(EC))])
    return out

class PSF:
    """Double-King PSF averaged over inclination (weights: Aeff x cos). dens(delta_rad, e_MeV, k) in 1/sr."""
    def __init__(s, nd=400):
        s.lde = np.log(np.geomspace(1e3, 5e5, 40)); s.ld = np.linspace(np.log(1e-5), np.log(np.radians(30)), nd)
        s.tab = np.zeros((4, len(s.lde), nd)); d = np.exp(s.ld)
        with fits.open(IRF + 'psf_P8R3_SOURCE_V3_PSF.fits') as h:
            for k in range(4):
                r = h[f'RPSF_PSF{k}'].data[0]; c0, c1, b = h[f'PSF_SCALING_PARAMS_PSF{k}'].data[0][0]
                le = .5 * np.log(r['ENERG_LO'] * r['ENERG_HI']); lc = .5 * (r['CTHETA_LO'] + r['CTHETA_HI'])
                P = {n: r[n].reshape(len(lc), len(le)) for n in ('NTAIL', 'SCORE', 'STAIL', 'GCORE', 'GTAIL')}
                w = np.clip(lc - .2, 0, None) * lc; w /= w.sum()
                for j, l in enumerate(s.lde):
                    sp = np.hypot(c0 * (np.exp(l) / 100) ** b, c1); x = d / sp; i = np.abs(le - l).argmin()
                    for m in range(len(lc)):
                        nt, sc, st, gc, gt = (P[n][m, i] for n in ('NTAIL', 'SCORE', 'STAIL', 'GCORE', 'GTAIL'))
                        K = lambda sg, g: (1 - 1 / g) / (2 * np.pi * sg**2) * (1 + x**2 / (2 * g * sg**2)) ** -g
                        fc = 1 / (1 + nt * st**2 / sc**2)
                        s.tab[k, j] += w[m] * (fc * K(sc, gc) + (1 - fc) * K(st, gt)) / sp**2
                    cum = np.r_[0, np.cumsum(np.diff(d) * np.pi * (d[1:] * s.tab[k, j, 1:] + d[:-1] * s.tab[k, j, :-1]))]
                    s.tab[k, j] /= cum[-1]
        s.cum = np.array([[np.r_[0, np.cumsum(np.diff(d) * np.pi * (d[1:] * t[1:] + d[:-1] * t[:-1]))] for t in tk] for tk in s.tab])
        s.d = d; s.ltab = np.log(s.tab)
    def je(s, e): return np.clip(np.rint((np.log(e) - s.lde[0]) / (s.lde[1] - s.lde[0])).astype(int), 0, len(s.lde) - 1)
    def dens(s, delta, e, k):
        f = np.clip((np.log(np.maximum(delta, 1.01e-5)) - s.ld[0]) / (s.ld[1] - s.ld[0]), 0, len(s.ld) - 1.001)
        i = f.astype(int); f = f - i; j = s.je(e)
        return np.exp(s.ltab[k, j, i] * (1 - f) + s.ltab[k, j, i + 1] * f)
    def draw(s, e, k, r):
        u = r.random(len(e)); j = s.je(e)
        return np.array([np.interp(a, s.cum[kk, jj], s.d) for a, kk, jj in zip(u, k, j)]) if len(e) else np.zeros(0)
    def r68(s, e, k): return np.degrees(np.interp(.68, s.cum[k, s.je(np.array(e))], s.d))

def _live(f):
    z = np.load(f); w = int(os.path.basename(f)[1:4]); pix = unit(*hp.pix2ang(NS_X, np.arange(768), lonlat=True)).astype('f4')
    s = slice(None, None, 3); a = unit(z['ra'][s], z['dec'][s]).astype('f4'); zz = unit(z['rz'][s], z['dz'][s]).astype('f4')
    lv = z['live'][s]; lv = lv * z['live'].sum() / max(lv.sum(), 1e-9)
    c = a @ pix.T; ok = (zz @ pix.T > np.cos(np.radians(100.))) & (c > .2)
    b = np.clip(((c - .2) / .025).astype(int), 0, 31) + 32 * np.arange(768)
    return w, np.bincount(b[ok], np.broadcast_to(lv[:, None], c.shape)[ok], 768 * 32).reshape(768, 32).astype('f4')

def build_exposure():                          # X[week, pix, ebin, k] cm2 s, zenith<100
    fs = sorted(glob.glob(D + '/sc/*.npz')); nw = int(os.path.basename(fs[-1])[1:4]) + 1
    A = aeff().astype('f4'); X = np.zeros((nw, 768, len(EC), 4), 'f4')
    with ProcessPoolExecutor(4) as ex:
        for w, L in ex.map(_live, fs, chunksize=8): X[w] = np.einsum('pc,kec->pek', L, A)
    np.save(D + '/expo.npy', X); return X

def _smooth(a):
    m, bl = a; return hp.alm2map(hp.almxfl(hp.map2alm(m, lmax=700, iter=1), bl), NS_B, lmax=700)

def build_background():                        # I[ebin, k, pix] ph/cm2/s/sr/MeV convolved with PSF, celestial coords
    np12 = hp.nside2npix(NS_B); th, ph = hp.pix2ang(NS_B, np.arange(np12)); rot = hp.Rotator(coord=['C', 'G']); tg, pg = rot(th, ph)
    l, b = np.degrees(pg) % 360, 90 - np.degrees(tg)
    with fits.open(IRF + 'share/fermitools/refdata/fermi/galdiffuse/gll_iem_v07.fits', memmap=True) as h:
        hd, cube = h[0].header, h[0].data; en = np.array(h['ENERGIES'].data.field(0), float)
        ix = np.rint((l - hd['CRVAL1']) / hd['CDELT1'] + hd['CRPIX1'] - 1).astype(int) % hd['NAXIS1']
        iy = np.clip(np.rint((b - hd['CRVAL2']) / hd['CDELT2'] + hd['CRPIX2'] - 1).astype(int), 0, hd['NAXIS2'] - 1)
        gal = []
        for e in EC:
            j = np.clip(np.searchsorted(en, e) - 1, 0, len(en) - 2); f = np.log(e / en[j]) / np.log(en[j + 1] / en[j])
            gal.append(np.exp(np.log(cube[j][iy, ix]) * (1 - f) + np.log(cube[j + 1][iy, ix]) * f))
    c = fits.open(D + '/fl16y.fit')[1].data; sp = hp.ang2pix(NS_B, c['RAJ2000'].astype(float), c['DEJ2000'].astype(float), lonlat=True)
    psf = PSF(); th = np.r_[0, psf.d]; jobs = []; meta = []
    for i, e in enumerate(EC):
        x = np.log(e / c['Pivot_Energy']); ok = c['LP_Flux_Density'] > 0
        f = np.where(ok, c['LP_Flux_Density'] * np.exp(-np.clip(c['LP_Index'] + c['LP_beta'] * x, -5, 20) * x), c['PL_Flux_Density'] * np.exp(-c['PL_Index'] * x))
        m = gal[i] + np.bincount(sp, np.nan_to_num(f), np12) / hp.nside2pixarea(NS_B)
        for k in range(4):
            bm = np.interp(np.linspace(0, np.radians(12), 6000), psf.d, psf.tab[k, psf.je(np.array(e))])
            jobs.append((m, np.clip(hp.beam2bl(bm, np.linspace(0, np.radians(12), 6000), 700), 0, None))); meta.append((i, k))
    I = np.zeros((len(EC), 4, np12), 'f4')
    with ProcessPoolExecutor(4) as ex:
        for (i, k), s in zip(meta, ex.map(_smooth, jobs)):
            iso = np.loadtxt(IRF + f'share/fermitools/refdata/fermi/galdiffuse/iso_P8R3_SOURCE_V3_PSF{k}_v1.txt')
            I[i, k] = np.maximum(s, .5 * gal[i].min()) + np.exp(np.interp(np.log(EC[i]), np.log(iso[:, 0]), np.log(iso[:, 1])))
    np.save(D + '/bkg.npy', I); return I

if __name__ == '__main__':
    if 'psf' in sys.argv:
        p = PSF(); print('R68 deg at 1,3,10,100 GeV by PSF type:'); [print(k, [round(float(p.r68(e, k)), 3) for e in (1e3, 3e3, 1e4, 1e5)]) for k in range(4)]
        A = aeff(); print('on-axis Aeff m2 summed over types', np.round(A.sum(0)[:, -1] / 1e4, 2))
    if 'expo' in sys.argv: X = build_exposure(); print('exposure total 1 GeV, 1e11 cm2 s: mean/min/max', *(np.round(g(X[..., 0, :].sum((0, 2))) / 1e11, 2) for g in (np.mean, np.min, np.max)))
    if 'bkg' in sys.argv: I = build_background(); print(I.shape, I[0, :, ].mean(1), (I <= 0).sum())
