r"""v2_dcegar.py - margin-raising CEGAR for the V2 margin at r = 1/3 (PATCH.md §9).  Loop: t = t_V2(X) (exact binary search + SAT);
target T = t + DELTA; take a V2 colouring of G_T(X) (SAT); add a point w blocking all three of its options at distance >= T (a same-part
point keeping its Voronoi colour, a colour-3 point, a colour-4 point; targets chosen among many random triples, best SLSQP slack).
Reports t_V2 and the free 5-colouring margin t* every 10 steps.  Usage: v2_dcegar.py DELTA ITERS SEED START"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
import c3b
DELTA, ITERS, SEED, START = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; MG = 1e-5
OUT = f'Borsuk/agents/open3b/out/v2dc_d{DELTA}_s{SEED}.npy'
def vor(Y): v = np.argmin(((Y[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); v[:3] = [0, 1, 2]; return v
def colour(X, T, free=False):
    n = len(X); v = vor(X); D2 = ((X[:, None] - X[None]) ** 2).sum(-1); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1))
    s = Cadical153(); var = lambda x, c: int(5 * x + c + 1)
    for x in range(n):
        al = list(range(5)) if free else [int(v[x]), 3, 4]
        if free and x < 3: al = [x]
        s.add_clause([var(x, c) for c in al])
        for c in range(5):
            if c not in al: s.add_clause([-var(x, c)])
    for x, y in zip(I, J):
        for c in range(5): s.add_clause([-var(x, c), -var(y, c)])
    if not s.solve(): s.delete(); return None
    m = set(t for t in s.get_model() if t > 0); s.delete()
    return np.array([[c for c in range(5) if var(x, c) in m][0] for x in range(n)])
def margin(X, free=False):
    n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); d = np.unique(D[np.triu_indices(n, 1)]); d = d[d > 0.6]
    lo, hi = 0, len(d) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if colour(X, d[mid], free) is not None: hi = mid
        else: lo = mid + 1
    below = d[d < d[lo]]; return below.max() if len(below) else 0
def cons_pt(w, X, t): return np.r_[R * R - w @ w - t, 1 - ((w[None] - P) ** 2).sum(1) - t, (1 - MG) - ((X[3:] - w) ** 2).sum(1) - t]
X = np.load(START)[:, :4]; t0 = time.time(); fails = 0
tv = margin(X); print(f'start n {len(X)}: t_V2 {tv:.5f}, t* {margin(X, True):.5f}', flush=True)
for it in range(ITERS):
    T = tv + DELTA; col = colour(X, T); v = vor(X)
    if col is None: tv = margin(X); continue
    best = (None, -1)
    for trial in range(40):
        k = int(rng.integers(3)); same = np.flatnonzero(col == k); c3 = np.flatnonzero(col == 3); c4 = np.flatnonzero(col == 4)
        tg = [X[int(rng.choice(a))] for a in (same, c3, c4) if len(a)]
        cen = -np.mean(tg, 0); cen[:2] = P[k][:2] * 0.5
        def cs(z, tg=tg, k=k):
            w, t = z[:4], z[4]; dW = ((w[:2][None] - P[:, :2]) ** 2).sum(1)
            return np.r_[cons_pt(w, X, t), [dW[l] - dW[k] - t for l in range(3) if l != k], [((w - y) ** 2).sum() - T * T - t for y in tg]]
        if cs(np.r_[cen, 0]).min() < -0.3: continue
        r = minimize(lambda z: -z[4], np.r_[cen + rng.normal(scale=0.05, size=4), -0.1], constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
        if cs(r.x).min() >= -1e-10 and r.x[4] > best[1]: best = (r.x[:4], r.x[4])
    if best[0] is None or best[1] < 1e-7: fails += 1
    else: X = np.vstack([X, best[0]]); tv = margin(X)
    if it % 10 == 0: print(f'it {it}: n {len(X)}, t_V2 {tv:.5f}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if fails >= 100: break
print(f'FINAL n {len(X)}: t_V2 {margin(X):.5f}, t* (free) {margin(X, True):.5f}', flush=True)
