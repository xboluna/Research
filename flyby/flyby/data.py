"""Merge weekly photon tables into one compact store with per-photon background intensity."""
import glob, os, sys
import numpy as np, healpy as hp
from response import *
BANDB = 4                                       # energy bin splitting the two local-normalisation bands (~3.5 GeV)
NS_I = 64                                       # photons are sorted by this pixel index for fast disc queries
def weeks_done(): return sorted(int(os.path.basename(f)[1:4]) for f in glob.glob(D + '/phot/w???.npz'))

def merge(out=None):
    ws = weeks_done(); X = np.load(D + '/expo.npy', mmap_mode='r'); I = np.load(D + '/bkg.npy', mmap_mode='r')
    P = {k: [] for k in ('t', 'e', 'k', 'w', 'ra', 'dec')}
    for w in ws:
        z = np.load(f'{D}/phot/w{w:03d}.npz'); ok = (z['psf'] < 4) & (z['e'] < 5e5)
        for a, b in (('t', 't'), ('e', 'e'), ('k', 'psf'), ('ra', 'ra'), ('dec', 'dec')): P[a].append(z[b][ok])
        P['w'].append(np.full(ok.sum(), w, 'i2'))
    P = {k: np.concatenate(v) for k, v in P.items()}
    ip = hp.ang2pix(NS_I, P['ra'].astype(float), P['dec'].astype(float), lonlat=True); o = np.argsort(ip, kind='stable'); ip = ip[o]; P = {k: v[o] for k, v in P.items()}
    b = np.clip(np.searchsorted(EB, P['e'], 'right') - 1, 0, 19).astype('u1'); pb = hp.ang2pix(NS_B, P['ra'].astype(float), P['dec'].astype(float), lonlat=True)
    P['b'] = b; P['I'] = I[b, P['k'], pb]
    # data/model normalisation: energy x psf type x ns8 pixel (high-count bins only, else energy-averaged)
    p8 = hp.ang2pix(8, P['ra'].astype(float), P['dec'].astype(float), lonlat=True)
    Xt = X[ws].sum(0); hi = hp.pix2ang(8, np.arange(768), lonlat=True); fine = hp.ang2pix(8, *hp.pix2ang(NS_B, np.arange(hp.nside2npix(NS_B)), lonlat=True), lonlat=True)
    n = np.zeros((768, 20, 4)); np.add.at(n, (p8, b, P['k']), 1)
    m = np.stack([[np.bincount(fine, I[i, k], 768) for k in range(4)] for i in range(20)]).transpose(2, 0, 1) * hp.nside2pixarea(NS_B) * DE[None, :, None] * Xt
    glob_r = n.sum(0) / m.sum(0); r8 = n.sum((1, 2)) / (m * glob_r).sum((1, 2))
    # local data/model ratio on ~1.5 deg scales in two bands (<3 GeV, >3 GeV); a mover spread over years barely perturbs it
    v64 = np.zeros((2, 12 * 64**2)); m64 = np.zeros_like(v64); bd = (b >= BANDB).astype(int); p256 = pb; up = hp.ang2pix(64, *hp.pix2ang(NS_B, np.arange(hp.nside2npix(NS_B)), lonlat=True), lonlat=True)
    np.add.at(v64, (bd, hp.ang2pix(64, P['ra'].astype(float), P['dec'].astype(float), lonlat=True)), 1)
    for i in range(20):
        for k in range(4): m64[int(i >= BANDB)] += np.bincount(up, I[i, k] * Xt[fine, i, k] * glob_r[i, k], 12 * 64**2) * hp.nside2pixarea(NS_B) * DE[i]
    loc = np.array([hp.smoothing(x, sigma=np.radians(sg)) / hp.smoothing(y, sigma=np.radians(sg)) for x, y, sg in zip(v64, m64, (1., 1.5))]).clip(.3, 3)
    P['I'] = (P['I'] * glob_r[b, P['k']] * loc[bd, hp.ang2pix(64, P['ra'].astype(float), P['dec'].astype(float), lonlat=True)]).astype('f4')
    v = unit(P['ra'], P['dec']).astype('f4'); st = np.searchsorted(ip, np.arange(12 * NS_I**2 + 1))
    np.savez(out or D + '/store.npz', t=P['t'], e=P['e'], k=P['k'], b=b, I=P['I'], v=v, w=P['w'], start=st, weeks=ws, norm=glob_r, loc=loc)
    return n, m, glob_r, loc
if __name__ == '__main__':
    n, m, g, loc = merge(D + '/store_test.npz' if 'test' in sys.argv else None)
    lat = hp.pix2ang(8, np.arange(768), lonlat=True); gb = hp.Rotator(coord=['C', 'G'])(np.radians(90 - lat[1]), np.radians(lat[0])); gb = 90 - np.degrees(gb[0]); hl = abs(gb) > 20
    print('photons', int(n.sum()), 'weeks', len(weeks_done())); print('data/model |b|>20 by energy (1->500 GeV):', np.round(n[hl].sum((0, 2)) / m[hl].sum((0, 2)), 3))
    print('by PSF type', np.round(n[hl].sum((0, 1)) / m[hl].sum((0, 1)), 3)); r = n.sum((1, 2)) / m.sum((1, 2))
    print('spatial scatter of ratio |b|>20: %.3f (Poisson %.3f)  plane |b|<10 mean %.3f' % (r[hl].std() / r[hl].mean(), (n[hl].sum((1, 2))**-.5).mean(), r[abs(gb) < 10].mean()))
