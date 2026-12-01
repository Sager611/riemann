#!/usr/bin/env python3
"""Far graph (distance >= THR) on U = T u C'_1 u C'_2 u C'_3 u (circles of radius s in the complement plane at a = 0)
inside the crux body (r = 1/3, no frame cuts unless FRAME=1).  5-colourability by CaDiCaL.
Usage: ucirc2.py N THR [radii comma list for a = 0 circles] [FRAME]"""
import sys, numpy as np
from pysat.solvers import Cadical153
N = int(sys.argv[1]); THR = float(sys.argv[2])
radii = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 and sys.argv[3] else [1 / np.sqrt(3)]
FRAME = int(sys.argv[4]) if len(sys.argv) > 4 else 0
R = 1 / np.sqrt(3)
phi = np.radians([90, 210, 330]); Ph = np.stack([np.cos(phi), np.sin(phi)], 1)
pts = [np.r_[R * Ph[i], 0, 0] for i in range(3)]
th = np.radians(np.arange(N) * 360 / N)
for i in range(3):
    for k in range(N): pts.append(np.r_[-(R / 2) * Ph[i], 0.5 * np.cos(th[k]), 0.5 * np.sin(th[k])])
for s in radii:
    for k in range(N): pts.append(np.r_[0, 0, s * np.cos(th[k]), s * np.sin(th[k])])
X = np.array(pts)
if FRAME: X = X[(np.abs(X[:, 2]) <= 0.5 + 1e-12) & (X[:, 3] <= 0.5 + 1e-12)]
n = len(X); assert np.all(np.sum(X ** 2, 1) <= 1 / 3 + 1e-12)
D = np.sqrt(np.sum((X[:, None] - X[None]) ** 2, 2))
E = [(a, b) for a in range(n) for b in range(a + 1, n) if D[a, b] >= THR]
K = 5; v = lambda a, c: a * K + c + 1
s = Cadical153()
for a in range(n): s.add_clause([v(a, c) for c in range(K)])
for a, b in E:
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
for i in range(3): s.add_clause([v(i, i)])
ok = s.solve(); print('N', N, 'THR', THR, 'radii', radii, 'frame', FRAME, 'n', n, 'edges', len(E), '5-colourable' if ok else 'UNSAT')
