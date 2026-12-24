"""Physics-locked flyby likelihood. A source at x(t)=n0+w t (units of its distance at epoch) with remaining lifetime tau
has direction x/|x|, flux ~ Ndot(T(tau-t))/|x|^2 and spectrum set by T(tau-t): brightness, motion and spectrum share parameters."""
import numpy as np, numba as nb, healpy as hp
from response import *
from astropy.io import fits
PC = 3.0857e18; KMS = 1e5 * YR / PC                       # pc/yr per km/s
BX = 4                                                     # energy bins >= BX (>~3.5 GeV): photon-by-photon static term
WT = (np.arange(0, 1100) - W0 + .5) * WEEK / YR            # week centre, yr since T0
def mass(tau): return 1e10 * (np.maximum(tau, 1e-9) * YR / 407)**(1 / 3)
def temp(tau): return 1.058e13 / mass(tau)                  # GeV
def ndot(tau):                                             # photons /MeV/s at EC, repo parametrisation (Ukwatta+16)
    x = (EC / 1e3) / temp(np.asarray(tau, float))[..., None]; th = .5 * (1 + np.tanh(10 * (x - .3)))
    fr = 6.339e23 * x**-1.5 * (1 - th) + 1.1367e24 * np.exp(-np.minimum(x, 500)) * th / (x * (x + 1))
    ly = np.log(np.maximum(x, 1e-9)); F = np.where(x <= 2, 1, np.exp(-.0962 - 1.982 * (ly - 1.908) * (1 + np.tanh(20 * (ly - 1.908)))))
    return (fr + 1.13e19 * x**6 / (np.expm1(np.clip(x, 1e-9, 500)) * F)) / 1e3

def make_mask():
    """True = usable. Drops |b|<8, bright or variable catalogued sources, extended sources (Sun/Moon: see sunmoon.py)."""
    n = hp.nside2npix(NS_B); lon, lat = hp.pix2ang(NS_B, np.arange(n), lonlat=True); g = hp.Rotator(coord=['C', 'G'])(np.radians(90 - lat), np.radians(lon))
    ok = np.abs(90 - np.degrees(g[0])) > 8; c = fits.open(D + '/fl16y.fit')[1].data; sg = np.nan_to_num(c['Signif_Avg']); var = np.nan_to_num(c['Variability_Index']) > 35
    rad = np.select([sg > 100, sg > 50, (sg > 20) & var, sg > 20, var, np.char.strip(c['Extended_Source_Name'].astype(str)) != ''], [3., 2., 1.5, 1., .7, 1.5], 0.)
    for v, a in zip(unit(c['RAJ2000'].astype(float), c['DEJ2000'].astype(float)), rad):
        if a: ok[hp.query_disc(NS_B, v, np.radians(a))] = False
    return ok

class Sky:
    def __init__(s, path=None):
        z = np.load(path or D + '/store.npz'); s.weeks = z['weeks']
        for a in ('t', 'e', 'k', 'b', 'I', 'v', 'w', 'start'): setattr(s, a, z[a])
        sm = np.load(D + '/sunmoon.npy', mmap_mode='r') if (path is None or path.endswith('/store.npz')) else True   # Sun/Moon photon cut
        s.X = np.load(D + '/expo.npy', mmap_mode='r'); s.norm = np.minimum(z['norm'], 1.); s.psf = PSF(); s.mask = make_mask(); ok = s.mask[hp.vec2pix(NS_B, *s.v.T.astype(float))] & ~((s.k == 0) & (s.b < BX)) & sm   # worst-PSF soft photons carry ~no information
        ip = hp.vec2pix(64, *s.v[ok].T.astype(float)); s.start = np.searchsorted(ip, np.arange(12 * 64**2 + 1))
        for a in ('t', 'e', 'k', 'b', 'I', 'v', 'w'): setattr(s, a, getattr(s, a)[ok])
        s.yr = ((s.t - T0) / YR).astype('f4')

def load_sky(path=None, seed=0, scramble=True, hook=None):
    s = Sky(path); s.frac = exposure_fraction(s)
    if scramble:
        r = np.random.default_rng(seed); p8 = hp.vec2pix(8, *s.v.T.astype(float)); o = np.argsort(p8, kind='stable'); c = np.searchsorted(p8[o], np.arange(769)); y = s.yr.copy()
        for i in range(768): a = o[c[i]:c[i + 1]]; y[a] = s.yr[a[r.permutation(len(a))]]
        s.yr = y
    if hook: hook(s)                                        # e.g. add injected photons before the static maps are built
    build_static(s)
    return s

def expected(s, n0, w, tau, d0):
    """Expected photons [week, ebin, k] (weeks in s.weeks) and direction per week, for distance d0 [pc] at epoch 0."""
    t = WT[s.weeks]; x = n0 + np.outer(t, w); r = np.linalg.norm(x, axis=1); al = tau - t > 0
    p = hp.vec2pix(8, *(x / r[:, None]).T); X = s.X[s.weeks, p] * s.norm * s.mask[hp.vec2pix(NS_B, *(x / r[:, None]).T)][:, None, None]
    m = X * (ndot(np.where(al, tau - t, 1.)) * DE)[:, :, None] / (4 * np.pi * (d0 * r * PC)**2)[:, None, None]
    m[:, :BX, 0] = 0; return m * al[:, None, None], x / r[:, None], al

@nb.njit(cache=True, fastmath=True)
def _fit(q, M):                                            # max_F sum log1p(F q) - F M  (F relative to predicted flux)
    if len(q) == 0: return 0., 0.
    f = 1e-3; best = 0.; bf = 0.
    lo, hi = 0., 1e4
    g0 = q.sum() - M
    if g0 <= 0: return 0., 0.
    for _ in range(60):
        f = .5 * (lo + hi) if hi < 1e4 else max(lo * 3, 1e-3)
        g = (q / (1 + f * q)).sum() - M
        if g > 0: lo = f
        else: hi = f
        if hi - lo < 1e-4 * hi: break
    f = .5 * (lo + hi); return 2 * (np.log1p(f * q).sum() - f * M), f

TG = np.array([.3, .5, .8, 1.3, 2.2, 4., 10., 40.])          # GeV, template temperatures for the static maps
def tau_of_T(T): return 407 * ((1.058e13 / T) / 1e10)**3 / YR
H = .125; NR = int(180 / H); DECC = -90 + H * (np.arange(NR) + .5); NC = np.maximum(1, np.round(360 * np.cos(np.radians(DECC)) / H)).astype(np.int64); OFF = np.r_[0, np.cumsum(NC)]
def cells(v):
    r = np.clip(((np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1))) + 90) / H).astype(int), 0, NR - 1); a = np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360
    return OFF[r] + np.minimum((a / 360 * NC[r]).astype(int), NC[r] - 1)

@nb.njit(parallel=True, fastmath=True)
def paint_lin(Q, amp, v, je, k, lt, ld0, dld, NC, OFF, rcut):
    nt = Q.shape[0]; nT = Q.shape[1]; n = len(k)            # Q[thread, template, cell] += amp[i,T] * PSF
    for th in nb.prange(nt):
        for i in range(th, n, nt):
            x, y, z = v[i, 0], v[i, 1], v[i, 2]; t = lt[k[i], je[i]]; R = rcut[k[i], je[i]]; cR = np.cos(np.radians(R))
            dec = np.degrees(np.arcsin(min(1., max(-1., z)))); ra = np.degrees(np.arctan2(y, x)) % 360
            for r in range(max(0, int((dec - R + 90) / H)), min(NR - 1, int((dec + R + 90) / H)) + 1):
                dc = np.radians(-90 + H * (r + .5)); cd, sd = np.cos(dc), np.sin(dc); nc = NC[r]; s = 360. / nc
                w = min(180., R / max(cd, 1e-3) * 1.05 + s); c0 = int(np.floor((ra - w) / s)); c1 = min(int(np.floor((ra + w) / s)), c0 + nc - 1)
                for c in range(c0, c1 + 1):
                    a = np.radians((c + .5) * s); cc = cd * np.cos(a) * x + cd * np.sin(a) * y + sd * z
                    if cc < cR: continue
                    f = min(max((.5 * np.log(max(2 * (1 - cc), 1e-8)) - ld0) / dld, 0.), len(t) - 1.001); m = int(f); p = np.exp(t[m] + (f - m) * (t[m + 1] - t[m])); q = OFF[r] + c % nc
                    for T in range(nT): Q[th, T, q] += amp[i, T] * p

def static_map(s, sel=None):
    """Q_T(x) = sum over ALL photons of Ndot_T(E) PSF / I: what a source parked at x would collect from the time-averaged sky."""
    i = np.arange(len(s.e)) if sel is None else sel; A = ndot(tau_of_T(TG)); amp = (A[:, s.b[i]] / A.sum(1)[:, None] / s.I[i]).T.astype('f4')
    rc = np.minimum(np.degrees(np.array([[np.interp(.95, s.psf.cum[k, j], s.psf.d) for j in range(len(s.psf.lde))] for k in range(4)])), 3.)
    s.rcut = rc; Q = np.zeros((4, len(TG), OFF[-1]), 'f4')
    paint_lin(Q, amp, s.v[i].astype('f8'), s.psf.je(s.e[i]), s.k[i].astype('i8'), s.psf.ltab, s.psf.ld[0], s.psf.ld[1] - s.psf.ld[0], NC, OFF, rc); return Q.sum(0)
# bins >= BX (>~3.5 GeV) are treated photon by photon, never via the map
def build_static(s, sel=None):
    i = np.arange(len(s.e)) if sel is None else sel; a, b = static_map(s, i[s.b[i] < BX]), static_map(s, i[s.b[i] >= BX])
    if sel is None: s.Q, s.Qh = a, b
    else: s.Q += a; s.Qh += b
def exposure_fraction(s):                                  # [week, ns8 pix]: share of livetime x area, as seen by the photons themselves
    x = s.X[s.weeks][:, :, 3:7].sum((2, 3)); return x / x.sum(0)

@nb.njit(cache=True)
def _slog(F, q):                                           # sum log(1 + F q) via running products (one log per ~1e200)
    s = 0.; p = 1.
    for i in range(len(q)):
        p *= 1. + F * q[i]
        if p > 1e200: s += np.log(p); p = 1.
    return s + np.log(p)
@nb.njit(cache=True, fastmath=True)
def _fit2(q, qb, M):                                       # max_F sum log1p(F q) - sum log1p(F qb) - F M ; qb = exact time-means for the strong photons
    best, bf = 0., 0.
    def_l, def_h = np.log(1e-2), np.log(1e2)
    for stage in range(3):
        n = 25 if stage == 0 else 9; c0, st = def_l, (def_h - def_l) / (n - 1); b1 = 0.; k1 = -1
        for i in range(n):
            F = np.exp(c0 + i * st); g = _slog(F, q) - _slog(F, qb) - F * M
            if g > b1: b1 = g; k1 = i
        if k1 < 0: break
        if b1 > best: best = b1; bf = np.exp(c0 + k1 * st)
        def_l, def_h = c0 + (k1 - 1) * st, c0 + (k1 + 1) * st
    return 2 * best, bf
@nb.njit(cache=True, fastmath=True)
def _close(x, v, cut):
    o1 = []; o2 = []; o3 = []
    a, b = x[0], x[len(x) - 1]; px = a[1] * b[2] - a[2] * b[1]; py = a[2] * b[0] - a[0] * b[2]; pz = a[0] * b[1] - a[1] * b[0]; pn = np.sqrt(px * px + py * py + pz * pz)
    nw = len(x); lin = pn > 1e-3; ph = np.zeros(nw)
    if lin:                                                 # tracks are planar arcs < 180 deg: week phases are monotone, so bisect them
        px /= pn; py /= pn; pz /= pn; ux, uy, uz = py * a[2] - pz * a[1], pz * a[0] - px * a[2], px * a[1] - py * a[0]
        for w in range(nw): ph[w] = np.arctan2(x[w, 0] * ux + x[w, 1] * uy + x[w, 2] * uz, x[w, 0] * a[0] + x[w, 1] * a[1] + x[w, 2] * a[2])
        for w in range(1, nw):
            if ph[w] < ph[w - 1]: lin = False; break
    for i in range(len(v)):
        lim = 1 - .5 * cut[i]**2; w0 = 0; w1 = nw
        if lin:
            sb = px * v[i, 0] + py * v[i, 1] + pz * v[i, 2]
            if abs(sb) > cut[i] * 1.02: continue
            r = lim / np.sqrt(max(1 - sb * sb, 1e-12)); hw = (np.arccos(r) if r < 1 else 0.) + 1e-4
            p = np.arctan2(v[i, 0] * ux + v[i, 1] * uy + v[i, 2] * uz, v[i, 0] * a[0] + v[i, 1] * a[1] + v[i, 2] * a[2]); w0 = np.searchsorted(ph, p - hw); w1 = np.searchsorted(ph, p + hw, 'right')
        for w in range(w0, w1):
            c = v[i, 0] * x[w, 0] + v[i, 1] * x[w, 1] + v[i, 2] * x[w, 2]
            if c > lim: o1.append(i); o2.append(w); o3.append(np.sqrt(max(2 - 2 * c, 1e-10)))
    return np.array(o1, np.int64), np.array(o2, np.int64), np.array(o3, np.float64)
RMAX = np.radians(3.)
def near(s, dirs):
    pix = np.unique(np.concatenate([hp.query_disc(64, d, RMAX, inclusive=True) for d in dirs[::max(1, len(dirs) // 200)]]))
    return np.concatenate([np.arange(s.start[p], s.start[p + 1]) for p in pix]) if len(pix) else np.zeros(0, int)

def ratios(s, n0, w, tau, d0, ph):
    """Signal/background intensity ratio for photons ph=(yr,e,k,b,I,v) given the unit-normalised physical model."""
    yr, e, k, b, I, v = ph; x = n0 + np.outer(yr, w); r = np.linalg.norm(x, axis=1); c = (x * v).sum(1) / r; rem = tau - yr
    m = (c > np.cos(RMAX)) & (rem > 0)
    if not m.any(): return np.zeros(0), m
    g = np.linspace(0, np.log(1e8), 300); L = np.log(ndot(1e-3 * np.exp(g)) + 1e-300)     # lookup in log lifetime
    j = np.clip(np.rint((np.log(np.maximum(rem[m], 1e-3)) - np.log(1e-3)) / (g[1] - g[0])).astype(int), 0, 299)
    delta = np.linalg.norm(x[m] / r[m, None] - v[m], axis=1); cut = delta < np.radians(s.rcut[k[m], s.psf.je(e[m])])
    return cut * np.exp(L[j, b[m]]) / (4 * np.pi * (d0 * r[m] * PC)**2) * s.psf.dens(delta, e[m], k[m]) / I[m], m

def ts_track(s, n0, w, tau, d0, ph, extra=None, parts=False):
    """Motion-only TS: photon positions/energies are given, only arrival times are tested. Expected term comes from the
    time-averaged data (s.Q) times the exposure fraction, so a static residual or stationary source scores <= 0.
    extra: photons in ph that are not in s.Q yet (single injections)."""
    t = WT[s.weeks]; x = n0 + np.outer(t, w); r = np.linalg.norm(x, axis=1); rem = tau - t; al = rem > 0
    q, mk = ratios(s, n0, w, tau, d0, ph)
    if not al.any() or len(q) == 0: return 0., 0.
    x = x[al] / r[al, None]; N = ndot(rem[al]); fw = s.frac[al, hp.vec2pix(8, *x.T)] / (4 * np.pi * (d0 * r[al] * PC)**2)
    lT = np.clip(np.interp(np.log(temp(rem[al])), np.log(TG), np.arange(len(TG))), 0, len(TG) - 1.001); j = lT.astype(int); g = lT - j; c = cells(x)
    M = (fw * N.sum(1) * (s.Q[j, c] * (1 - g) + s.Q[j + 1, c] * g)).sum()
    if extra is not None and (extra[3] < BX).any():
        _, e, k, b, I, v = (a[extra[3] < BX] for a in extra); dl = np.sqrt(np.maximum(2 - 2 * (x @ v.T), 1e-10)); m = dl < RMAX; iw, ii = np.nonzero(m)
        M += (fw[iw] * N[iw, b[ii]] * s.psf.dens(dl[iw, ii], e[ii], k[ii]) / I[ii]).sum()
    st = max(1, len(x) // 480); xs = x[::st]; b, e, k, I, v = ph[3], ph[1], ph[2], ph[4], ph[5]; hi = np.flatnonzero(b >= BX); qb = np.zeros(0)
    if len(hi):                                             # exact exposure-weighted mean S/B over the mission, for on-time AND off-time photons
        ix, iw, dl = _close(xs, v[hi].astype('f8'), np.radians(s.rcut[k[hi], s.psf.je(e[hi])])); ii = hi[ix]; wi = iw * st; full = np.zeros(len(b))
        np.add.at(full, ii, st * fw[wi] * N[wi, b[ii]] * s.psf.dens(dl, e[ii], k[ii]) / I[ii]); qb = full[full > 0]
    if parts: return *_fit2(q.astype('f8'), qb, float(M)), q, mk, qb, M, t[al], x, fw * N.sum(1)
    return _fit2(q.astype('f8'), qb, float(M))

def inject(s, n0, w, tau, d0, r):
    mu, dr, _ = expected(s, n0, w, tau, d0); n = r.poisson(mu); iw, b, k = np.nonzero(n); c = n[iw, b, k]; iw, b, k = (np.repeat(a, c) for a in (iw, b, k))
    N = len(iw); yr = WT[s.weeks][iw] + (r.random(N) - .5) * WEEK / YR; yr = np.minimum(yr, tau - 1e-6)
    e = EB[b] * (EB[b + 1] / EB[b])**r.random(N)
    x = n0 + np.outer(yr, w); x /= np.linalg.norm(x, axis=1)[:, None]
    dl = s.psf.draw(e, k, r); a = np.cross(x, r.normal(size=(N, 3))); a /= np.maximum(np.linalg.norm(a, axis=1), 1e-12)[:, None]
    v = x * np.cos(dl)[:, None] + a * np.sin(dl)[:, None]
    o = s.mask[hp.vec2pix(NS_B, *v.T)] if N else np.zeros(0, bool)
    return yr[o], e[o], k[o], b[o], v[o], float(mu.sum())
