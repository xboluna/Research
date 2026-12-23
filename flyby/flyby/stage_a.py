"""Stage A: real-sky detectability. Inject population-drawn flybys into the time-scrambled LAT sky, score at the true track."""
import sys, warnings; warnings.filterwarnings('ignore')
import numpy as np, healpy as hp
from concurrent.futures import ProcessPoolExecutor
from tracks import *
from tracks import _fit
def population(n, r, years, Tmin=.3, rmax=.1):
    """Importance sample; weight = expected number per unit ndot [pc^-3 yr^-1]. Uniform in remaining lifetime."""
    lt0, lt1 = -1., np.log10(407 * ((1.058e13 / Tmin) / 1e10)**3 / YR); tau = 10**r.uniform(lt0, lt1, n)
    v = r.normal(0, 156., (n, 3)); u = np.array([-0.4830, 0.7347, 0.4765]); v -= 232 * u    # Sun's motion, towards l=90 b~0, equatorial
    d = rmax * r.random(n); n0 = r.normal(size=(n, 3)); n0 /= np.linalg.norm(n0, axis=1)[:, None]
    return n0, v * KMS / d[:, None], tau, d, tau * np.log(10) * (lt1 - lt0) * 4 * np.pi * d**2 * rmax / n
def draw_pool(S, nmax, seed, cut=10):
    """nmax flybys drawn proportional to their weight among those with > cut expected photons (cheap proxy)."""
    r = np.random.default_rng(seed); P = population(400000, r, 18); WTmax = WT[S.weeks[-1]]
    t = np.linspace(.2, WTmax, 12); X = P[0][:, None] + P[1][:, None] * t[None, :, None]; al = P[2][:, None] > t; G = np.geomspace(1e-3, 1e8, 200)
    fl = (np.interp(np.log(np.maximum(P[2][:, None] - t, 1e-3)), np.log(G), (ndot(G) * DE).sum(1)) * al / (4 * np.pi * (P[3][:, None] * np.linalg.norm(X, axis=2) * PC)**2)).mean(1)
    N = fl * S.frac.shape[0] * 7.7e11 / 950 ; c = np.flatnonzero(N > cut); W = P[4][c].sum(); pk = r.choice(c, nmax, p=P[4][c] / W)
    P = [a[pk] for a in P]; P[4] = np.full(nmax, W / nmax); return P, W, len(c)
def one(i):
    n0, w, tau, d0, wt = (a[i] for a in P); r = np.random.default_rng(10_000 + i)
    mu, dirs, al = expected(S, n0, w, tau, d0)
    if mu.sum() < 5: return None
    g = near(S, dirs[al]); bg = (S.yr[g], S.e[g], S.k[g], S.b[g], S.I[g], S.v[g])
    yr, e, k, b, v, M = inject(S, n0, w, tau, d0, r)
    pi = hp.vec2pix(64, *v.T); I = np.zeros(len(yr))        # local background intensity at injected photons: nearest real photon in same bin class
    pb = hp.vec2pix(NS_B, *v.T); I = np.array([BK[bb, kk, pp] for bb, kk, pp in zip(b, k, pb)]) * NORM[b, k] * LOC[(b >= 4).astype(int), hp.vec2pix(64, *v.T)] if len(yr) else I
    ph = tuple(np.concatenate([a, c]) for a, c in zip(bg, (yr, e, k, b, I, v)))
    ts, F = ts_track(S, n0, w, tau, d0, ph, (yr, e, k, b, I, v)); t0, _ = ts_track(S, n0, w, tau, d0, bg); st = 0.
    t = WT[S.weeks][al]; x = n0 + np.outer(t, w); R2 = (x**2).sum(1); om = np.degrees(np.linalg.norm(np.cross(x, w), axis=1) / R2)
    gb = np.degrees(np.arcsin(np.clip(dirs[al].mean(0) / np.linalg.norm(dirs[al].mean(0)) @ np.array([-0.8677, -0.1981, 0.4560]), -1, 1)))
    return i, wt, M, ts, F, t0, st, np.median(om), R2.max() / R2.min(), tau, d0 * np.sqrt(R2.min()), gb
if __name__ == '__main__':
    path = D + ('/store_test.npz' if 'test' in sys.argv else '/store.npz'); nmax = int(sys.argv[1]); out = sys.argv[2]
    S = load_sky(path); z = np.load(path); NORM, LOC = z['norm'], z['loc']; BK = np.load(D + '/bkg.npy', mmap_mode='r')
    P, W, nc = draw_pool(S, nmax, 1)
    print('candidates', nc, 'pool N/ndot %.3e' % W, flush=True)
    with ProcessPoolExecutor(4) as ex: R = np.array([x for x in ex.map(one, range(nmax), chunksize=4) if x])
    np.save(out, R); wt, M, ts, F, t0, st = R[:, 1:7].T
    for th in (25, 50, 60, 80): print(f'TS>{th}: N/ndot track {wt[ts > th].sum():.2e}')
    m = ts > 50; print('bias F (50<TS):', np.round(np.percentile(F[m], [16, 50, 84]), 2), ' background-only TS at same tracks: max %.1f, mean %.2f' % (t0.max(), t0.mean()))
