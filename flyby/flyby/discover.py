"""One sky through the frozen hot-channel search.   discover.py KIND SEED OUT.pkl [N]
KIND: null | flyby (N population-drawn flybys injected) | flare (N stationary flares injected) | real (needs ../FROZEN.json; run once)."""
import json, os
from endtoend import *
from veto import *
LLR_CUT = (20., 19., 18.5); TS_KEEP = 40.
def flares(s, n, seed):
    """Stationary flares at random unmasked places: log-uniform duration (1 h - 3 yr) and counts, power-law spectra."""
    r = np.random.default_rng(seed); P = [[] for _ in range(6)]; truth = []; BKm = np.load(D + '/bkg.npy', mmap_mode='r'); wk = WT[s.weeks]
    while len(truth) < n:
        x = r.normal(size=3); x /= np.linalg.norm(x)
        if not s.mask[hp.vec2pix(NS_B, *x)]: continue
        dur = 10**r.uniform(-3.9, .5); t0 = r.uniform(0, 18.3); N = r.poisson(10**r.uniform(.9, 2.2)); g = r.uniform(1.6, 2.6); 
        e = 1e3 * (1 - r.random(N))**(-1 / (g - 1)); e = e[e < 5e5]; N = len(e)
        if N < 3: continue
        yr = t0 + dur * r.random(N); k = r.integers(0, 4, N); b = np.clip(np.searchsorted(EB, e, 'right') - 1, 0, 19); dl = s.psf.draw(e, k, r); a = np.cross(x, r.normal(size=(N, 3))); a /= np.linalg.norm(a, axis=1)[:, None]
        v = x * np.cos(dl)[:, None] + a * np.sin(dl)[:, None]; o = s.mask[hp.vec2pix(NS_B, *v.T)] & (yr < wk[-1]) & ~((k == 0) & (b < BX)); yr, e, k, b, v = (q[o] for q in (yr, e, k, b, v))
        I = np.array([BKm[i, j, q] for i, j, q in zip(b, k, hp.vec2pix(NS_B, *v.T))]) * NORM[b, k] * LOC[(b >= BX).astype(int), hp.vec2pix(64, *v.T)] if len(yr) else np.zeros(0)
        for L, q in zip(P, (yr, e, k, b, I, v)): L.append(q)
        truth.append((*x, t0, dur, len(yr), g))
    add(s, [np.concatenate(q) for q in P]); return np.array(truth)
def flybys(s, n, seed):
    P, W, _ = A.draw_pool(s, n, 100 + seed, 30); BKm = np.load(D + '/bkg.npy', mmap_mode='r'); acc = []
    for i in range(n):
        yr, e, k, b, v, m = inject(s, *(P[j][i] for j in range(4)), np.random.default_rng(seed * 100000 + i))
        I = np.array([BKm[x, y, q] for x, y, q in zip(b, k, hp.vec2pix(NS_B, *v.T))]) * NORM[b, k] * LOC[(b >= BX).astype(int), hp.vec2pix(64, *v.T)] if len(yr) else np.zeros(0); acc.append((yr, e, k, b, I, v))
    add(s, [np.concatenate([a[j] for a in acc]) for j in range(6)]); return dict(P=P, W=W, n=np.array([len(a[0]) for a in acc]))
def _one(j):
    import endtoend as E
    dt, tr, it = E.CANDS[j]; ts, n0, w, tau, _ = refine(E.S, tr, dt); f = jackknife(E.S, n0, w, tau)[1:] if ts > TS_KEEP else (np.nan,) * 3
    return dict(tier=it, llr=float(tr[4][0]), ts=ts, n0=n0, w=w, tau=tau, r1=f[0], r2=f[1], path=f[2])
if __name__ == '__main__':
    kind, seed, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; n = int(sys.argv[4]) if len(sys.argv) > 4 else 0; t0 = time.time()
    if kind == 'real':
        fz = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'FROZEN.json'))); assert fz['frozen'] and not os.path.exists(out), 'analysis not frozen, or already unblinded'
    z = np.load(D + '/store.npz'); NORM, LOC = z['norm'], z['loc']; info = {}
    def hook(s):
        if kind == 'flare': info['flares'] = flares(s, n, seed)
        if kind == 'flyby': info.update(flybys(s, n, seed))
    import endtoend as E
    S = load_sky(None, seed, kind != 'real', hook); print(f'{kind} {seed}: loaded {len(S.e)} photons {time.time() - t0:.0f}s', flush=True)
    c = [k for k in candidates(S, 9., npeak=1200 if n else 400, log=lambda x: print(x, flush=True), tiers=HOT) if k[1][4][0] >= (LLR_CUT[k[2]] if len(sys.argv) < 6 else float(sys.argv[5]))]; t1 = time.time(); print('candidates per tier', np.bincount([k[2] for k in c], minlength=3), flush=True)
    E.S, E.CANDS = S, c
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(_one, range(len(c)), chunksize=2))
    R.sort(key=lambda r: -r['ts']); print(f'refined in {time.time() - t1:.0f}s; top TS', np.round([r['ts'] for r in R[:8]], 1))
    if kind == 'flyby':
        info['found'] = match(info['P'], [(0, r['ts'], 0, r['n0'], r['w'], r['tau']) for r in R], S.weeks)
        def true_ts(i):
            n0, w, tau, d0 = (info['P'][j][i] for j in range(4)); _, dr, al = expected(S, n0, w, tau, d0); g = near(S, dr[al]) if al.any() else np.zeros(0, int)
            return ts_track(S, n0, w, tau, d0, tuple(a[g] for a in (S.yr, S.e, S.k, S.b, S.I, S.v)))[0] if len(g) else 0.
        info['true'] = np.array([true_ts(i) for i in range(n)])
    pickle.dump(dict(R=R, kind=kind, seed=seed, **info), open(out, 'wb')); print(f'total {time.time() - t0:.0f}s', flush=True)
