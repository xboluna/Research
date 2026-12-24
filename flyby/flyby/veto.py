"""Path jackknife. Scrambled skies contain no flares, but the real sky does (AGN, bursts). A stationary flare can only add score while the
track passes over it, i.e. within ~1 deg of path. So delete the one or two best 1-deg stretches of path and ask what score remains."""
from blind import *
def jackknife(s, n0, w, tau, L=1.0):
    """(TS, TS left without the best stretch, TS left without the best two, path length [deg])."""
    t = WT[s.weeks]; x = n0 + np.outer(t, w); x /= np.linalg.norm(x, axis=1)[:, None]; al = tau > t
    if not al.any(): return 0., 0., 0., 0.
    g = near(s, x[al]); ph = tuple(a[g] for a in (s.yr, s.e, s.k, s.b, s.I, s.v)); r = ts_track(s, n0, w, tau, .01, ph, parts=True)
    if len(r) == 2 or r[1] <= 0: return 0., 0., 0., 0.
    TS, F, q, mk, qb, M, ta, xa, sig = r; y = ph[0][mk].astype('f8'); pl = np.r_[0, np.cumsum(np.degrees(np.linalg.norm(np.diff(xa, axis=0), axis=1)))]
    pen = np.log1p(F * qb).sum() + F * M; cp = np.r_[0, np.cumsum(sig)] / sig.sum() * pen; edge = np.r_[ta - .5 * WEEK / YR, ta[-1] + .5 * WEEK / YR]; pe = np.interp(edge, ta, pl)
    o = np.argsort(y); y = y[o]; c = np.r_[0, np.cumsum(np.log1p(F * q[o]))]; hit = c[1:] > c[:-1] + 1e-3; yy = y[hit]
    gain = np.zeros(len(yy)); t2 = np.interp(np.interp(yy, edge, pe) + L, pe + 1e-9 * np.arange(len(pe)), edge, right=edge[-1])
    net = lambda a, b: (c[np.searchsorted(y, b, 'right')] - c[np.searchsorted(y, a, 'left')]) - (np.interp(b, edge, cp) - np.interp(a, edge, cp))
    if len(yy) == 0: return TS, TS, TS, pl[-1]
    gain = net(yy, t2); i = int(np.argmax(gain)); r1 = TS - 2 * max(gain[i], 0); ok = (t2 < yy[i]) | (yy > t2[i])
    return TS, r1, r1 - 2 * max(gain[ok].max() if ok.any() else 0., 0), pl[-1]
