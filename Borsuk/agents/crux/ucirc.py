#!/usr/bin/env python3
"""Far graph (pairs at distance >= 1 - EPS) on U_N = T u C'_1 u C'_2 u C'_3 inside the type-3 crux body (r = 1/3).
T: unit equilateral triangle on a great circle; C'_i: circle of radius 1/2 centred at the edge midpoint opposite P_i,
in the plane parallel to the complement Pi^perp (N points each).  5-colourability by CaDiCaL (pysat).
Usage: ucirc.py N [EPS] [extra]"""
import sys, itertools, numpy as np
from pysat.solvers import Cadical153
N = int(sys.argv[1]); EPS = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-9
R = 1 / np.sqrt(3)
phi = np.radians([90, 210, 330]); Ph = np.stack([np.cos(phi), np.sin(phi)], 1)
pts = [np.r_[R * Ph[i], 0, 0] for i in range(3)]; lab = ['P%d' % (i + 1) for i in range(3)]
th = np.radians(np.arange(N) * 360 / N)
for i in range(3):
    for k in range(N):
        pts.append(np.r_[-(R / 2) * Ph[i], 0.5 * np.cos(th[k]), 0.5 * np.sin(th[k])]); lab.append('C%d_%d' % (i + 1, k))
X = np.array(pts); n = len(X)
assert np.all(np.sum(X ** 2, 1) <= 1 / 3 + 1e-12)
D = np.sqrt(np.sum((X[:, None] - X[None]) ** 2, 2))
E = [(a, b) for a in range(n) for b in range(a + 1, n) if D[a, b] >= 1 - EPS]
print('n', n, 'edges', len(E), 'maxdist', round(D.max(), 4))
K = 5; v = lambda a, c: a * K + c + 1
s = Cadical153()
for a in range(n): s.add_clause([v(a, c) for c in range(K)])
for a, b in E:
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
for i in range(3): s.add_clause([v(i, i)])   # symmetry: P_i gets colour i
ok = s.solve(); print('5-colourable' if ok else 'UNSAT')
if ok:
    m = set(l for l in s.get_model() if l > 0)
    col = [next(c for c in range(K) if v(a, c) in m) for a in range(n)]
    for i in range(3): print('circle', i + 1, ''.join(str(col[3 + i * N + k]) for k in range(N)))
