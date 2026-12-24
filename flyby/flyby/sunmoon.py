"""Flag photons near the Sun (<3 deg) or Moon (<2.5 deg, allows ~1 deg orbital parallax). Writes sunmoon.npy (True = keep), aligned with store.npz."""
import numpy as np, sys
from concurrent.futures import ThreadPoolExecutor
from response import *
from astropy.time import Time
from astropy.coordinates import get_body
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None; iers.conf.iers_degraded_accuracy = 'ignore'
if __name__ == '__main__':
    z = np.load(D + '/store.npz'); t = z['t']; v = z['v']; st = 3600.
    g = np.arange(t.min() - 2 * st, t.max() + 3 * st, st); T = Time(51910 + 7.428703703703703e-4 + g / 86400, format='mjd', scale='tt')
    i = ((t - g[0]) / st).astype('i4'); f = ((t - g[0]) / st - i).astype('f4')
    def body(nm, r):
        ok = np.ones(len(t), bool)
        c = get_body(nm, T)                 # geocentric; never .icrs, which is seen from the barycentre
        u = unit(c.ra.deg, c.dec.deg).astype('f4'); print(nm, 'at start', c.ra.deg[0], c.dec.deg[0], flush=True); h = np.zeros(6)
        for a in range(0, len(t), 4000000):
            q = slice(a, a + 4000000); p = u[i[q]] * (1 - f[q])[:, None] + u[i[q] + 1] * f[q][:, None]; d = np.degrees(np.linalg.norm(p / np.linalg.norm(p, axis=1)[:, None] - v[q], axis=1)); ok[q] &= d > r; h += np.histogram(d, [0, 1, 2, 3, 4, 5, 6])[0]
        print(nm, 'photons per sq deg in 1-deg rings', np.round(h / (np.pi * np.diff(np.arange(7)**2)), 0), flush=True)
        return ok
    with ThreadPoolExecutor(2) as ex: ok = np.logical_and(*ex.map(lambda a: body(*a), (('sun', 3.), ('moon', 2.5))))
    np.save(D + '/sunmoon.npy', ok); print('removed', (~ok).sum(), 'fraction %.4f' % (~ok).mean())
