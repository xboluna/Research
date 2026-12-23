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
    for it, (dt, (w0, w1), (s0, s1), f0) in enumerate(tiers):
        T = time.time(); L = build_maps(s, dt, f0); T1 = time.time(); r = run_pairs(L, dt, v, t, w0, w1, s0, min(s1, WT[s.weeks[-1]]), thr); del L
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
