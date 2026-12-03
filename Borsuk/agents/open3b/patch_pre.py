r"""patch_pre.py - forced-patch PRECOLOURING extension (open3b, orchestrator 0413): colour every point within RHO of contact p_k with colour k
(the contacts are mutually diametral, so they need three colours; a zone of radius RHO < T/2 has no internal far pair) and test whether
G_T(X) (pairs at distance >= T) has a 5-colouring extending it; also the minimal T for which the precoloured extension exists (bisection).
Usage: patch_pre.py RHO files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import c3b
RHO = float(sys.argv[1]); R = 1 / np.sqrt(3)
def load(f):
    if f.endswith('.txt'): return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts(X):
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < 1e-6)
    for a, b, c in itertools.combinations(S[:400], 3):
        if all(abs(np.linalg.norm(X[i] - X[j]) - 1) < 1e-6 for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < 1e-6:
            return [a, b, c]
    return None
def var(i, c): return int(5 * int(i) + int(c) + 1)
def solve(n, D, T, pre):
    s = Cadical153()
    for i in range(n):
        s.add_clause([var(i, c) for c in range(5)])
    I, J = np.nonzero(np.triu(D >= T - 1e-12, 1))
    for i, j in zip(I, J):
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    for i, c in pre.items(): s.add_clause([var(i, c)])
    ok = s.solve(); s.delete(); return ok
for f in sys.argv[2:]:
    X = load(f); n = len(X); ci = contacts(X)
    D = np.sqrt(np.maximum(c3b.dist2(X), 0)); dc = np.sqrt(np.maximum(c3b.dist2(X, X[ci]), 0))
    pre = {int(i): int(np.argmin(dc[i])) for i in range(n) if dc[i].min() <= RHO + 1e-12}
    def tmin(prec):
        lo, hi = 0.5, 1.0 + 1e-9
        if not solve(n, D, hi, prec): return None
        for _ in range(30):
            mid = (lo + hi) / 2
            if solve(n, D, mid, prec): hi = mid
            else: lo = mid
        return hi
    t_free = tmin({int(ci[k]): k for k in range(3)}); t_pre = tmin(pre)
    print(f'{f.split("/")[-1]:28s} n {n:4d}: zone points (RHO {RHO}) {len(pre)}; optimal margin with only the contacts precoloured {t_free:.5f}; '
          f'with the whole zones precoloured {"none <= 1" if t_pre is None else f"{t_pre:.5f}"}', flush=True)
