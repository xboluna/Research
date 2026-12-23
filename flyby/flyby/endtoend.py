"""End-to-end blind test: inject N population-drawn flybys at once into a scrambled sky, search without truth, match afterwards."""
import sys, pickle, warnings; warnings.filterwarnings('ignore')
from blind import *
import stage_a as A
def add(s, inj):                                            # merge injected photons, keep pixel order
    for a, b in zip(('yr', 'e', 'k', 'b', 'I', 'v'), inj): setattr(s, a, np.concatenate([getattr(s, a), np.asarray(b, getattr(s, a).dtype)]))
    ip = hp.vec2pix(64, *s.v.T.astype(float)); o = np.argsort(ip, kind='stable'); s.start = np.searchsorted(ip[o], np.arange(12 * 64**2 + 1))
    for a in ('yr', 'e', 'k', 'b', 'I', 'v'): setattr(s, a, getattr(s, a)[o])
def candidates(s, thr, seedE=1e4, log=print, npeak=400, tiers=TIERS):
    m = s.e > seedE; v, t = s.v[m], s.yr[m]; out = []
    for it, (dt, (w0, w1), (s0, s1), f0, g) in enumerate(tiers):
        T = time.time(); L = build_maps(s, dt, f0, g); T1 = time.time(); r = run_pairs(L, dt, v, t, w0, w1, s0, min(s1, WT[s.weeks[-1]]), thr); del L
        log(f'  tier {it}: maps {T1 - T:.0f}s pairs {time.time() - T1:.0f}s seeds {m.sum()} hits {len(r)} top {np.sort(r[:, 0])[-3:]}'); r = r[np.argsort(-r[:, 0])]; keep = []
        for row in r:                                       # greedy de-duplication: same track if within 0.8 deg at both of its own seed times
            tr = seed_track(s, row, v, t); q = [tr[0], v[int(row[2])]]; tq = [t[int(row[1])], t[int(row[2])]]
            if not any(max(np.linalg.norm(q[i] - (k[0] * np.cos(k[2] * (tq[i] - k[3])) + k[1] * np.sin(k[2] * (tq[i] - k[3])))) for i in (0, 1)) < .014 for k in keep):
                keep.append(tr)
                if len(keep) >= npeak: break
        out += [(dt, k) for k in keep]
    return out
def _ref(j):
    dt, tr = CANDS[j]; ts, n0, w, tau, ph = refine(S, tr, dt); return j, ts, 0., n0, w, tau
def refine_all(s, c, n=4):
    global S, CANDS; S, CANDS = s, c
    with ProcessPoolExecutor(n) as ex: return list(ex.map(_ref, range(len(c)), chunksize=4))

def sep_deg(tr1, tr2, t):
    d = []
    for n0, w in (tr1, tr2): x = n0 + np.outer(t, w); d.append(x / np.linalg.norm(x, axis=1)[:, None])
    return np.degrees(np.linalg.norm(d[0] - d[1], axis=1))
if __name__ == '__main__':
    seed, ninj, npeak, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; path = D + ('/store_test.npz' if 'test' in sys.argv else '/store.npz')
    z = np.load(path); NORM, LOC = z['norm'], z['loc']; BK = np.load(D + '/bkg.npy', mmap_mode='r'); T0_ = time.time(); info = {}
    def hook(s):
        if not ninj: return
        P, W, _ = A.draw_pool(s, ninj, 100 + seed); acc = []; M = []
        for i in range(ninj):
            yr, e, k, b, v, m = inject(s, *(P[j][i] for j in range(4)), np.random.default_rng(seed * 100000 + i)); M.append(m)
            I = np.array([BK[x, y, q] for x, y, q in zip(b, k, hp.vec2pix(NS_B, *v.T))]) * NORM[b, k] * LOC[(b >= BX).astype(int), hp.vec2pix(64, *v.T)] if len(yr) else np.zeros(0); acc.append((yr, e, k, b, I, v))
        add(s, [np.concatenate([a[j] for a in acc]) for j in range(6)]); info.update(P=P, W=W, M=np.array(M), n=np.array([len(a[0]) for a in acc]))
    S = load_sky(path, seed, True, hook); print(f'loaded {len(S.t)} photons, {time.time() - T0_:.0f}s', flush=True)
    c = candidates(S, 9., npeak=npeak, log=lambda x: print(x, flush=True), tiers=TEST_TIERS if 'test' in sys.argv else TIERS); T1 = time.time()
    tr = [None] * ninj
    if ninj:                                                 # what the likelihood gives at the true track (ceiling for any seeding scheme)
        def true_ts(i):
            n0, w, tau, d0 = (info['P'][j][i] for j in range(4)); _, dr, al = expected(S, n0, w, tau, d0); g = near(S, dr[al]) if al.any() else np.zeros(0, int)
            return ts_track(S, n0, w, tau, d0, tuple(a[g] for a in (S.yr, S.e, S.k, S.b, S.I, S.v))) if len(g) else (0., 0.)
        tr = np.array([true_ts(i) for i in range(ninj)])
    R = refine_all(S, c); R.sort(key=lambda r: -r[1]); print(f'refined {len(R)} in {time.time() - T1:.0f}s; top TS', np.round([r[1] for r in R[:10]], 1))
    found = np.zeros(ninj)
    for i in range(ninj):
        n0, w, tau = (info['P'][j][i] for j in range(3)); t = np.linspace(.1, min(tau, WT[S.weeks[-1]]), 40)
        for r in R:
            tt = t[t < r[5]]
            if len(tt) > 3 and np.median(sep_deg((n0, w), (r[3], r[4]), tt)) < .7: found[i] = max(found[i], r[1])
    pickle.dump(dict(R=R, found=found, true=tr, **info), open(out, 'wb'))
    if ninj:
        w = info['W'] / ninj
        for th in (30, 40, 50, 60, 80): print(f'TS>{th}: N/ndot at true track {w * (tr[:, 0] > th).sum():.2e} | blind-recovered {w * (found > th).sum():.2e} | recovery {(found[tr[:, 0] > th] > th).mean():.2f}')
    print(f'total {time.time() - T0_:.0f}s')
