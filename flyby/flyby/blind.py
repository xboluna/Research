"""Stage B: blind all-sky track search. Pairs of >10 GeV photons propose great-circle tracks; each is scored on
precomputed per-time-bin log-likelihood-ratio maps (best contiguous stretch in time); survivors get the full physical fit."""
import sys, os, time, warnings; warnings.filterwarnings('ignore')
import numpy as np, numba as nb, healpy as hp
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
from tracks import *
from tracks import _fit, _close
def shape(T): f = ndot(np.array(tau_of_T(T))); return f / (f * DE).sum()     # unit 1-500 GeV flux template

@nb.njit(inline='always')
def cell(x, y, z, NC, OFF):
    r = int((np.degrees(np.arcsin(min(1., max(-1., z)))) + 90) / H); r = min(max(r, 0), NR - 1)
    a = np.degrees(np.arctan2(y, x)); a = a + 360 if a < 0 else a
    return OFF[r] + min(int(a / 360 * NC[r]), NC[r] - 1)

@nb.njit(parallel=True, fastmath=True)
def paint(L, order, st, v, j, q0, lt, je, k, ld0, dld, NC, OFF, qmin=.02):
    nd = lt.shape[2]                                       # one thread per time bin: no races
    for tb in nb.prange(L.shape[0]):
        for ii in range(st[tb], st[tb + 1]):
            i = order[ii]; t = lt[k[i], je[i]]; x, y, z = v[i, 0], v[i, 1], v[i, 2]
            dmax = 0
            for m in range(nd - 1, -1, -1):
                if q0[i] * np.exp(t[m]) > qmin: dmax = m; break
            R = np.degrees(np.exp(ld0 + dld * dmax))
            if R > 4: R = 4.
            dec = np.degrees(np.arcsin(z)); ra = np.degrees(np.arctan2(y, x)) % 360; cR = np.cos(np.radians(R))
            for r in range(max(0, int((dec - R + 90) / H)), min(NR - 1, int((dec + R + 90) / H)) + 1):
                dc = np.radians(-90 + H * (r + .5)); cd, sd = np.cos(dc), np.sin(dc); n = NC[r]; s = 360. / n
                w = min(180., R / max(cd, 1e-3) * 1.05 + s); c0 = int(np.floor((ra - w) / s)); c1 = int(np.floor((ra + w) / s)); c1 = min(c1, c0 + n - 1)
                for c in range(c0, c1 + 1):
                    a = np.radians((c + .5) * s); cc = cd * np.cos(a) * x + cd * np.sin(a) * y + sd * z
                    if cc < cR: continue
                    d2 = max(2 * (1 - cc), 1e-8); f = min(max((.5 * np.log(d2) - ld0) / dld, 0.), nd - 1.001); m = int(f)
                    L[tb, OFF[r] + c % n] += np.log1p(q0[i] * np.exp(t[m] + (f - m) * (t[m + 1] - t[m])))

def _paint(s, rows, nrow, amp, qmin=.02):
    L = np.zeros((nrow, OFF[-1]), 'f4'); o = np.argsort(rows, kind='stable'); st = np.searchsorted(rows[o], np.arange(nrow + 1))
    paint(L, o, st, s.v.astype('f8'), rows, amp.astype('f4'), s.psf.ltab, s.psf.je(s.e), s.k.astype('i8'), s.psf.ld[0], s.psf.ld[1] - s.psf.ld[0], NC, OFF, qmin); return L
_geo = {}
def _geom(s):
    if not _geo:
        ra = np.concatenate([(np.arange(n) + .5) * 360 / n for n in NC]); de = np.repeat(DECC, NC); _geo.update(p8=hp.ang2pix(8, ra, de, lonlat=True), ok=s.mask[hp.ang2pix(NS_B, ra, de, lonlat=True)])
    return _geo['p8'], _geo['ok']
def build_maps(s, dt, f0, g, T=20.):
    """L[t, x]: LLR of the photons in time bin t for a source of flux f0 at x, minus the time-averaged sky's own contribution.
    g = fraction of the mission a track of this speed tier dwells within a PSF: the per-bin penalty is log1p(g q)/g, which is
    exact for a parked source (g=1: static residuals cancel) and tends to the usual linear term for fast movers (g->0)."""
    tmax = WT[s.weeks[-1]] + .01; nt = int(np.ceil(tmax / dt)); q0 = f0 * shape(T)[s.b] / s.I
    L = _paint(s, np.clip((s.yr / dt).astype(int), 0, nt - 1), nt, q0); Q = _paint(s, np.arange(len(s.e)) % 8, 8, q0 * g, .02 * g).sum(0) / g
    p8, ok = _geom(s); wb = np.clip((WT[s.weeks] / dt).astype(int), 0, nt - 1); fb = np.zeros((nt, 768)); np.add.at(fb, wb, s.frac)
    for t in range(nt): L[t] -= (fb[t][p8] * Q).astype('f4'); L[t][~ok] = 0
    return L

@nb.njit(parallel=True, fastmath=True)
def pairs(L, dt, v, t, sidx, rst, sra, ra, dec, wmin, wmax, tmin, tmaxsep, thr, NC, OFF, pivots):
    """For pivot photon a and later partner b: great-circle track; score = best contiguous LLR containing [ta,tb]."""
    nt = L.shape[0]; P = len(pivots); out = np.full((P, 8), 0., np.float32)
    for pi in nb.prange(P):
        a = pivots[pi]; best = thr; lim = min(wmax * tmaxsep, 95.)
        for rw in range(max(0, int(dec[a] - lim + 90)), min(179, int(dec[a] + lim + 90)) + 1):    # 1-deg declination rows, RA-sorted
          i0, i1 = rst[rw], rst[rw + 1]
          if i1 <= i0: continue
          e1 = max(abs(rw - 90.), abs(rw - 89.)); z = np.sin(np.radians(lim)) / max(np.cos(np.radians(min(abs(dec[a]), 90.))), 1e-6)
          dra = 180. if (abs(dec[a]) + lim >= 89. or z >= 1.) else np.degrees(np.arcsin(z)) + .01
          for wrap in range(3):
            r0 = ra[a] - dra + 360 * (wrap - 1); r1 = ra[a] + dra + 360 * (wrap - 1)
            if dra >= 180.:
                if wrap != 1: continue
                r0, r1 = -1., 361.
            if r1 < 0 or r0 > 360: continue
            c0 = i0 + np.searchsorted(sra[i0:i1], r0); c1 = i0 + np.searchsorted(sra[i0:i1], r1)
            for ci in range(c0, c1):
                b = sidx[ci]; sep = t[b] - t[a]
                if sep < tmin or sep > tmaxsep: continue
                c = v[a, 0] * v[b, 0] + v[a, 1] * v[b, 1] + v[a, 2] * v[b, 2]
                if c < -0.2: continue
                th = np.arccos(min(1., c)); om = np.degrees(th) / sep
                if om < wmin or om > wmax: continue
                sn = max(np.sin(th), 1e-9); ex = (v[b, 0] - c * v[a, 0]) / sn; ey = (v[b, 1] - c * v[a, 1]) / sn; ez = (v[b, 2] - c * v[a, 2]) / sn; rt = th / sep
                ja = min(int(t[a] / dt), nt - 1); jb = min(int(t[b] / dt), nt - 1); S = 0.; bad = False; n = 0
                for j in range(ja, jb + 1):
                    p = rt * ((j + .5) * dt - t[a]); cp, sp = np.cos(p), np.sin(p)
                    S += L[j, cell(v[a, 0] * cp + ex * sp, v[a, 1] * cp + ey * sp, v[a, 2] * cp + ez * sp, NC, OFF)]; n += 1
                    if n > 12 and S < 1.: bad = True; break
                if bad or S < thr * .3: continue
                r = 0.; g = 0.; j2 = jb
                for j in range(jb + 1, nt):
                    p = rt * ((j + .5) * dt - t[a]); cp, sp = np.cos(p), np.sin(p); r += L[j, cell(v[a, 0] * cp + ex * sp, v[a, 1] * cp + ey * sp, v[a, 2] * cp + ez * sp, NC, OFF)]
                    if r > g: g = r; j2 = j
                    if r < g - 8: break
                r2 = 0.; g2 = 0.; j1 = ja
                for j in range(ja - 1, -1, -1):
                    p = rt * ((j + .5) * dt - t[a]); cp, sp = np.cos(p), np.sin(p); r2 += L[j, cell(v[a, 0] * cp + ex * sp, v[a, 1] * cp + ey * sp, v[a, 2] * cp + ez * sp, NC, OFF)]
                    if r2 > g2: g2 = r2; j1 = j
                    if r2 < g2 - 8: break
                S += g + g2
                if S > best: best = S; out[pi, 0] = S; out[pi, 1] = a; out[pi, 2] = b; out[pi, 3] = om; out[pi, 4] = j1; out[pi, 5] = j2
    return out

def run_pairs(L, dt, v, t, wmin, wmax, tmin, tsep, thr, chunk=6000):
    v = v.astype('f8'); t = t.astype('f8'); dec = np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1))); ra = np.degrees(np.arctan2(v[:, 1], v[:, 0])) % 360
    row = np.clip((dec + 90).astype(int), 0, 179); o = np.lexsort((ra, row)); rst = np.searchsorted(row[o], np.arange(181)); piv = np.arange(len(t)); res = []
    for i in range(0, len(piv), chunk): res.append(pairs(L, dt, v, t, o, rst, ra[o], ra, dec, wmin, wmax, tmin, tsep, thr, NC, OFF, piv[i:i + chunk]))
    r = np.concatenate(res); return r[r[:, 0] > 0]

def params_to_track(p, tm, base):
    n, e1, e2 = base; nm = n + p[0] * e1 + p[1] * e2; W = p[2] * e1 + p[3] * e2 + p[4] * n; x0 = nm - W * tm; a = np.linalg.norm(x0)
    return x0 / a, W / a, tm, 10**p[5]
def seed_track(s, row, v, t):
    a, b = int(row[1]), int(row[2]); va, vb = v[a].astype(float), v[b].astype(float); th = np.arccos(np.clip(va @ vb, -1, 1)); sep = t[b] - t[a]
    ex = vb - (va @ vb) * va; ex /= max(np.linalg.norm(ex), 1e-9); return va, ex, th / sep, float(t[a]), row
LTMAX = np.log10(tau_of_T(.8))      # coldest source the hot channel may fit; colder ones are not modelled well enough (see README)
def refine(s, tr, dt, full=True):
    va, ex, rt, ta, row = tr; t1, t2 = row[4] * dt, (row[5] + 1) * dt; tm = .5 * (t1 + t2); p = rt * (tm - ta)
    n = va * np.cos(p) + ex * np.sin(p); e1 = -va * np.sin(p) + ex * np.cos(p); base = (n, e1, np.cross(n, e1)); tl = WT[s.weeks]
    pp = rt * (tl - ta); dirs = va * np.cos(pp)[:, None] + ex * np.sin(pp)[:, None]; g = near(s, dirs); ph0 = tuple(a[g] for a in (s.yr, s.e, s.k, s.b, s.I, s.v))
    # keep only photons that can matter within ~1 deg of the seed track: soft ones on-time, hard ones on- or off-time (static term)
    pu = rt * (ph0[0].astype('f8') - ta); on = np.linalg.norm(va * np.cos(pu)[:, None] + ex * np.sin(pu)[:, None] - ph0[5], axis=1); rc = np.radians(s.rcut[ph0[2], s.psf.je(ph0[1])] + 1.0)
    keep = on < rc; h = np.flatnonzero((ph0[3] >= BX) & ~keep)
    if len(h):
        hx, _, _ = _close(dirs[::max(1, len(dirs) // 300)], ph0[5][h].astype('f8'), rc[h] - np.radians(.4)); keep[h[np.unique(hx)]] = True
    ph0 = tuple(a[keep] for a in ph0); end = tl[-1]
    def f(q, ph=ph0):
        if not (-1.5 < q[5] < LTMAX) or np.abs(q[4]) > 3 or 10**q[5] < .3: return 0.
        n0, w, _, tau = params_to_track(q, tm, base); return -ts_track(s, n0, w, tau, .01, ph)[0]
    best = None
    for tau in {round(float(max(t2, .5)) + .2, 2), 30., 1e4}:
        q0 = np.array([0, 0, rt, 0, 0, np.log10(tau)]); v0 = f(q0)
        if best is None or v0 < best[0]: best = (v0, q0)
    v0, q = best; sc = np.array([.002, .002, .001, .001, .03, .15]); T = max(t2 - t1, .5); sc[2:4] = .003 / T * 2
    for it in range(2 if full else 1):
        sim = np.vstack([q] + [q + sc * np.eye(6)[i] * (1 if it == 0 else -.5) for i in range(6)])
        r = minimize(f, q, method='Nelder-Mead', options=dict(initial_simplex=sim, maxfev=(140, 260)[it], xatol=1e-5, fatol=.05)); q = r.x
        if -r.fun < 28: break
    n0, w, _, tau = params_to_track(q, tm, base); return -r.fun, n0, w, tau, ph0
"""Search tiers: time bin [yr], speed range [deg/yr], pair separation [yr], reference 1-500 GeV flux, dwell fraction,
template temperature [GeV], seed photon energy range [MeV], minimum PSF class. Hot holes seed on >10 GeV photons; cool ones
(peak photon energy ~5-6 T) are closer, faster, and need few-GeV seeds."""
HOT = [(.5, (0., .3), (3., 19.), 1e-10, .25, 20., (1e4, 5e5), 0), (.25, (.25, 1.), (2., 14.), 1.5e-10, .05, 20., (1e4, 5e5), 0),
       (.0625, (.9, 4.), (.5, 3.5), 3e-10, .01, 20., (1e4, 5e5), 0)]
COOL = [(.0625, (.6, 4.), (.4, 2.5), 2e-10, .01, 1.5, (4e3, 3e4), 2), (.04, (3., 13.), (.08, .9), 5e-10, .004, 1.5, (4e3, 3e4), 2),
        (.0625, (.6, 4.), (.3, 1.6), 2e-10, .01, .5, (2e3, 7e3), 3), (.04, (3., 13.), (.08, .6), 5e-10, .004, .5, (2e3, 7e3), 3)]
TIERS = HOT      # COOL is NOT validated: cold fits (T<0.3 GeV) give null-sky TS in the hundreds. Opt in with "cool" on the command line.
TEST_TIERS = [(.25, (0., 1.), (.5, 2.6), 5e-10, .4, 20., (1e4, 5e5), 0), (.0625, (.9, 5.), (.3, 2.6), 5e-10, .06, 20., (1e4, 5e5), 0)]
