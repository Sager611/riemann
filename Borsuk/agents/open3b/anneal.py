"""anneal.py - search for admissible crux sets (r = 1/3) with large beta_5 (= min over 5-colourings of max monochromatic
distance), by simulated annealing over N free points (contacts fixed).  Usage: anneal.py N ITERS SEED [init.npy]"""
import sys, math; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from pysat.solvers import Cadical153
N, ITERS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
def colourable(D, t):
    n = len(D); s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(5)])
    I, J = np.nonzero(np.triu(D >= t - 1e-12, 1))
    for i, j in zip(I.tolist(), J.tolist()):
        for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    for k in range(3): s.add_clause([v(k, k)])
    ok = s.solve(); s.delete(); return ok
def beta5(X, lo=0.6):
    D = np.sqrt(c3b.dist2(X)); vals = np.unique(np.round(D[np.triu_indices(len(X), 1)], 9)); vals = vals[vals >= lo]
    # binary search over distinct distance values: smallest t such that colourable(t) -> beta5 = largest distance value v with not colourable(v)
    a, b = 0, len(vals) - 1
    if colourable(D, vals[0]): return vals[0] if len(vals) else lo
    while a < b:          # invariant: not colourable at vals[a]
        m = (a + b + 1) // 2
        if colourable(D, vals[m]): b = m - 1
        else: a = m
    return vals[a]          # max monochromatic distance forced >= vals[a]
def admissible_pt(z, X, skip=None):
    if z @ z > 1 / 3: return False
    d = np.sum((X - z) ** 2, 1)
    if skip is not None: d[skip] = 0
    return np.all(d <= 1.0)
def rand_pt(X):
    for _ in range(10000):
        d = rng.normal(size=4); d /= np.linalg.norm(d); z = d * c3b.R * (1.0 if rng.uniform() < 0.5 else rng.uniform() ** 0.25)
        if admissible_pt(z, X): return z
    return None
X = c3b.P.copy()
if len(sys.argv) > 4: X = np.load(sys.argv[4])
while len(X) < 3 + N:
    z = rand_pt(X)
    if z is None: break
    X = np.vstack([X, z])
cur = beta5(X); best = cur; bestX = X.copy(); temp = 0.01
for it in range(ITERS):
    i = rng.integers(3, len(X)); sc = 0.08 * rng.uniform() ** 2
    z = X[i] + rng.normal(size=4) * sc
    if rng.uniform() < 0.3:  # snap to sphere
        z = z / np.linalg.norm(z) * c3b.R
    if not admissible_pt(z, X, skip=i): continue
    Y = X.copy(); Y[i] = z; val = beta5(Y)
    if val >= cur or rng.uniform() < math.exp((val - cur) / temp):
        X, cur = Y, val
        if cur > best: best, bestX = cur, X.copy()
    temp = max(1e-4, temp * 0.999)
    if it % 500 == 0: print(f'it {it} cur {cur:.4f} best {best:.4f}', flush=True)
np.save(f'Borsuk/agents/open3b/out/anneal_N{N}_s{seed}.npy', bestX)
print('best beta5', best, 'admissible', c3b.admissible(bestX, 1e-9))

