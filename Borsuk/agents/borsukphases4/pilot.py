"""Pilot for the N-partite clique search of REDUCTION.md (Monte Carlo cell counts, numerical).
Point cell: boxes of side h in (a0,a1), side hd in delta, side ht in the bearing; interval bounds of F = 3 a.a' + 2BB'cos(D) - dd'.
Depth 1: cell pairs of one bad-pair domain (reserve arc of 120 deg, B >= 1/2) whose F-range meets 0.
Depth 2, 3: fraction of such cells in rotated domains that stay compatible (F_max >= 0 for all four point pairs) with the cells chosen before.
usage: pilot.py nsamples h1 h2 ..."""
import numpy as np, math, sys
RAD = math.pi/180; rng = np.random.default_rng(5); n = int(sys.argv[1]); BMIN = 0.5
def cells(m, h, hd, ht, lo, hi):
    """random lattice cells (centres) that meet the patch; returns bounds arrays and the total number of lattice cells"""
    na, nd, nt = int(math.ceil(1.5/h)), int(math.ceil(0.5/hd)), max(1, int(math.ceil((hi-lo)/ht)))
    i, j, k, t = rng.integers(0, na, m), rng.integers(0, na, m), rng.integers(0, nd, m), rng.integers(0, nt, m)
    a0l, a1l, dl, tl = i*h, j*h, k*hd, lo + t*ht; a0h, a1h, dh, th = a0l+h, a1l+h, dl+hd, np.minimum(tl+ht, hi)
    a2l, a2h = np.maximum(0, 1+dl-a0h-a1h), 1+dh-a0l-a1l; ok = a2h > 0
    lo_a, hi_a = np.stack([a0l, a1l, a2l], 1), np.stack([a0h, a1h, np.maximum(a2h, 0)], 1)
    B2h = 1.5 + dh**2/2 - 1.5*(lo_a**2).sum(1); B2l = 1.5 + dl**2/2 - 1.5*(hi_a**2).sum(1); ok &= B2h >= BMIN**2
    return dict(al=lo_a, ah=hi_a, dl=dl, dh=dh, tl=tl, th=th, Bl=np.sqrt(np.maximum(B2l, BMIN**2)), Bh=np.sqrt(np.maximum(B2h, 0))), ok, na*na*nd*nt
def F(x, y, rot=0.0):
    p_l, p_h = (x['al']*y['al']).sum(1), (x['ah']*y['ah']).sum(1); D1, D2 = y['tl'] + rot - x['th'], y['th'] + rot - x['tl']
    c = np.cos(np.stack([D1, D2])*RAD); cl, ch = c.min(0), c.max(0)
    ch = np.where(np.floor(D2/360) > np.floor(D1/360 - 1e-12), 1.0, ch); cl = np.where(np.floor((D2-180)/360) > np.floor((D1-180)/360 - 1e-12), -1.0, cl)
    P = np.stack([x['Bl']*y['Bl'], x['Bh']*y['Bh']]); qh = np.maximum(P[0]*ch, P[1]*ch); ql = np.minimum(P[0]*cl, P[1]*cl)
    return 3*p_l + 2*ql - x['dh']*y['dh'], 3*p_h + 2*qh - x['dl']*y['dl']
take = lambda d, ix: {k: v[ix] for k, v in d.items()}
print('arc 120 deg: x in [0,27], y in [93,120]'); prev = None
for h in map(float, sys.argv[2:]):
    hd, ht = 2*h, max(1.0, 60*h); m = n; x, okx, nx = cells(m, h, hd, ht, 0, 27); y, oky, ny = cells(m, h, hd, ht, 93, 120)
    lo, hi = F(x, y); live = okx & oky & (lo <= 0) & (hi >= 0); c1 = live.mean()*nx*ny; ix = np.where(live)[0]; width = np.median((hi-lo)[live]) if len(ix) else float('nan')
    X, Y = take(x, ix), take(y, ix); K = len(ix); out = []
    for off in (75.0, 180.0):
        r1, r2 = rng.integers(0, K, 30000), rng.integers(0, K, 30000); u = [take(X, r1), take(Y, r1)]; v = [take(X, r2), take(Y, r2)]
        good = np.ones(len(r1), bool)
        for p in u:
            for q in v: good &= F(p, q, off)[1] >= 0
        out.append(good.mean())
    r = [rng.integers(0, K, 30000) for _ in range(3)]; g3 = np.ones(30000, bool); T = [[take(X, q), take(Y, q)] for q in r]
    for a, b, off in ((0, 1, 75.0), (0, 2, 180.0), (1, 2, 105.0)):
        for p in T[a]:
            for q in T[b]: g3 &= F(p, q, off)[1] >= 0
    s = '' if prev is None else ' growth exponent %.1f' % (math.log(c1/prev[1])/math.log(prev[0]/h))
    print('h=%.3f  F-width %.2f  depth 1: %.1e cells%s | surviving fraction depth 2: %.2f (75 deg) %.2f (180 deg), depth 3: %.3f' % (h, width, c1, s, *out, g3.mean())); prev = (h, c1)
