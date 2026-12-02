"""b5ascent.py - greedy beta5 ascent for admissible crux sets (open3b): X <- X + argmax_z beta5(X + z) over sampled admissible z.
Usage: b5ascent.py START.npy NSTEPS NCAND SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from pysat.solvers import Cadical153
start, NSTEPS, NCAND, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
SPH = len(sys.argv) > 5 and sys.argv[5] == 'sph'
rng = np.random.default_rng(seed)
def colourable(D, t):
    n = len(D); s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(5)])
    I, J = np.nonzero(np.triu(D >= t - 1e-12, 1))
    for i, j in zip(I.tolist(), J.tolist()):
        for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    for k in range(3): s.add_clause([v(k, k)])
    ok = s.solve(); s.delete(); return ok
def beta5(D, lo=0.6):
    vals = np.unique(np.round(D[np.triu_indices(len(D), 1)], 10)); vals = vals[vals >= lo]
    if len(vals) == 0 or colourable(D, vals[0]): return lo
    a, b = 0, len(vals) - 1
    while a < b:
        m = (a + b + 1) // 2
        if colourable(D, vals[m]): b = m - 1
        else: a = m
    return vals[a]
X = np.load(start); D = np.sqrt(c3b.dist2(X)); cur = beta5(D)
print('start n', len(X), 'beta5', round(cur, 5), flush=True)
for step in range(NSTEPS):
    n = NCAND; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * (np.ones(n) if SPH else np.where(rng.uniform(size=n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25)); Z = d * r[:, None]
    xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z2 = X[xi] + u * rng.uniform(cur, 1.0, size=(n, 1))
    if SPH: Z2 = Z2 / np.linalg.norm(Z2, axis=1, keepdims=True) * c3b.R
    Z = np.vstack([Z, Z2])
    Z = Z[(np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
    # prefilter: candidates with many far partners (>= cur) in X
    DZ = np.sqrt(c3b.dist2(Z, X)); score = np.sum(DZ >= cur, 1)
    order = np.argsort(-score)[:60]
    best = (cur, None)
    for k in order:
        Dn = np.zeros((len(X) + 1, len(X) + 1)); Dn[:-1, :-1] = D; Dn[-1, :-1] = DZ[k]; Dn[:-1, -1] = DZ[k]
        b = beta5(Dn, lo=best[0])
        if b > best[0] + 1e-9: best = (b, k)
    if best[1] is None:
        k = int(order[0])     # no improvement: add the most constrained candidate anyway
    else: k = int(best[1])
    X = np.vstack([X, Z[k]]); D = np.sqrt(c3b.dist2(X)); cur = beta5(D)
    if step % 5 == 0 or best[1] is not None: print(f'step {step} n {len(X)} beta5 {cur:.5f}', flush=True)
np.save(f'Borsuk/agents/open3b/out/b5asc_' + ('sph' if SPH else 'all') + f'_s{seed}.npy', X)
print('final n', len(X), 'beta5', cur, 'admissible', c3b.admissible(X, 1e-9))

