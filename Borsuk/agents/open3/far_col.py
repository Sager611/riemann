"""open3/far_col.py - chromatic test of far graphs G_{>=t}(X) (pairs at distance >= t) with CaDiCaL (pysat); agent open3."""
import sys, numpy as np, math
from fractions import Fraction as F
from pysat.solvers import Cadical153
def load(path):
    if path.endswith('.npy'): return np.load(path)
    X = []
    for line in open(path):
        if line.startswith('#'): continue
        tok = line.split('#')[0].split()
        X.append([float(F(tok[2*i])) + float(F(tok[2*i+1])) * math.sqrt(3) for i in range(4)])
    return np.array(X)
def colourable(X, t, K=5, sym=True):
    n = len(X); D2 = np.sum((X[:, None] - X[None]) ** 2, 2)
    E = np.argwhere(np.triu(D2 >= t * t - 1e-12, 1))
    s = Cadical153(); v = lambda i, c: int(i) * K + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(K)])
    for i, j in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    if sym:  # contacts 0,1,2 pairwise far: fix their colours
        for k in range(3): s.add_clause([v(k, k)])
    ok = s.solve(); s.delete()
    return ok, len(E)
if __name__ == '__main__':
    X = load(sys.argv[1])
    for t in map(float, sys.argv[2:]):
        ok, m = colourable(X, t)
        print(f't={t}: edges {m}, 5-colourable {ok}', flush=True)
