"""Second pass on one sky from discover.py: cluster candidates, polish the fits to convergence, then apply the two flare tests.
finalize.py KIND SEED IN.pkl OUT.pkl [N] [workers]. Identical treatment for null, flyby, flare and real skies."""
import discover as X
from discover import *
from scipy.optimize import minimize
TS_IN = 50.; PER_CLUSTER = 3
def track(r, t): x = r['n0'] + np.outer(t, r['w']); return x / np.linalg.norm(x, axis=1)[:, None]
def cluster(R, end):
    """Keep at most PER_CLUSTER fits per group of tracks that share >= 1 yr within 0.7 deg of a higher-scoring one."""
    t = np.linspace(0, end, 185); heads = []; keep = []
    for r in sorted(R, key=lambda r: -r['ts']):
        if r['ts'] < TS_IN: break
        x = track(r, t); a = t < r['tau']
        for h in heads:
            if (((x * h[0]).sum(1) > np.cos(np.radians(.7))) & a & h[1]).sum() >= 10: h[2] += 1; ok = h[2] <= PER_CLUSTER; g = h[3]; break
        else: g = len(heads); heads.append([x, a, 1, g]); ok = True
        if ok: keep.append(dict(r, cluster=g))
    return keep
def polish(s, n0, w, tau):
    end = min(WT[s.weeks[-1]], tau - .05); tm = .5 * end; x = n0 + w * tm; a = np.linalg.norm(x); n = x / a; W = w / a; e1 = W - (W @ n) * n; e1 /= max(np.linalg.norm(e1), 1e-12); base = (n, e1, np.cross(n, e1))
    q = np.array([0, 0, W @ e1, 0, W @ n, np.log10(tau)]); best = None; dirs = n0 + np.outer(np.linspace(0, end, 300), w); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    g = near(s, dirs); ph = tuple(z[g] for z in (s.yr, s.e, s.k, s.b, s.I, s.v)); d = (ph[5].astype('f8') @ dirs[::3].T).max(1); keep = d > np.cos(np.radians(s.rcut[ph[2], s.psf.je(ph[1])] + .8)); ph = tuple(z[keep] for z in ph)
    def f(q):
        if not (-1.5 < q[5] < LTMAX) or abs(q[4]) > 3 or 10**q[5] < .3: return 0.
        a_, b_, _, t_ = params_to_track(q, tm, base); return -ts_track(s, a_, b_, t_, .01, ph)[0]
    v = f(q); T = max(end, .5)
    for it in range(8):
        sc = np.array([.0015, .0015, .003 / T, .003 / T, .02, .1]) * (1, -1, .3, -2, 1, -.3, 3, -1)[it]; r = minimize(f, q, method='Nelder-Mead', options=dict(initial_simplex=np.vstack([q] + [q + sc * np.eye(6)[i] for i in range(6)]), maxfev=300, xatol=1e-6, fatol=.02))
        gain = v - r.fun
        if gain > 0: v = r.fun; q = r.x
        if it >= 3 and gain < .3: break
    a_, b_, _, t_ = params_to_track(q, tm, base); return -v, a_, b_, t_
def gof(s, n0, w, tau):
    """Largest Poisson deviance, over all time windows, by which arrived signal weight exceeds what the fitted flyby itself predicts there."""
    mu, dr, al = expected(s, n0, w, tau, .01); g = near(s, dr[al]); r = ts_track(s, n0, w, tau, .01, tuple(a[g] for a in (s.yr, s.e, s.k, s.b, s.I, s.v)), parts=True)
    if len(r) == 2 or r[1] <= 0: return 999.
    F, q, mk = r[1:4]; y = s.yr[g][mk].astype('f8'); p = F * q / (1 + F * q); o = np.argsort(y); y = y[o]; p = p[o]; k = p > .02; y = y[k]; p = p[k]; n = len(y)
    if n < 3: return 999.
    t = WT[s.weeks]; E = np.interp(y, np.r_[t - .5 * WEEK / YR, t[-1] + .5 * WEEK / YR], np.r_[0, np.cumsum(F * mu.sum((1, 2)))]); cp = np.r_[0, np.cumsum(p)]; best = 0.
    for i in range(n):
        O = cp[i + 1:] - cp[i]; e = np.maximum(E[i:] - E[i], 1e-3); m = O > e
        if m.any(): best = max(best, float((2 * (O[m] * np.log(O[m] / e[m]) - (O[m] - e[m]))).max()))
    return best
def _fin(r):
    ts, n0, w, tau = polish(X.FS, r['n0'], r['w'], r['tau']); J = jackknife(X.FS, n0, w, tau); return dict(r, ts0=r['ts'], ts=ts, n0=n0, w=w, tau=tau, r1=J[1], r2=J[2], path=J[3], gof=gof(X.FS, n0, w, tau))
if __name__ == '__main__':
    kind, seed, fin, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]; n = int(sys.argv[5]) if len(sys.argv) > 5 else 0; nw = int(sys.argv[6]) if len(sys.argv) > 6 else 4; sub = int(sys.argv[7]) if len(sys.argv) > 7 else 0; t0 = time.time()
    d = pickle.load(open(fin, 'rb')); assert d['kind'] == kind and d['seed'] == seed; z = np.load(D + '/store.npz'); X.NORM, X.LOC = z['norm'], z['loc']
    X.FS = load_sky(None, seed, kind != 'real', (lambda s: X.flares(s, n, seed)) if kind == 'flare' else (lambda s: X.flybys(s, n, seed)) if kind == 'flyby' else None)
    c = cluster(d['R'], WT[X.FS.weeks[-1]]); nc = len(c)
    if sub and kind == 'flare' and nc > sub: c = [c[i] for i in np.random.default_rng(seed).choice(nc, sub, False)]     # flare skies only: random audit sample
    print(kind, seed, 'fits', len(d['R']), '-> clustered', nc, '-> polish', len(c), flush=True)
    with ProcessPoolExecutor(nw) as ex: d['R'] = sorted(ex.map(_fin, c, chunksize=1), key=lambda r: -r['ts'])
    pickle.dump(d, open(out, 'wb')); print(f'finalized in {time.time() - t0:.0f}s; top', [(round(r['ts0'], 1), round(r['ts'], 1), round(r['r1'], 1), round(r['gof'], 1)) for r in d['R'][:6]], flush=True)
