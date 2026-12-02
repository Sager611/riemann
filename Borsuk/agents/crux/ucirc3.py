#!/usr/bin/env python3
"""ucirc3.py - far graph (distance >= 1 - TOL) on structured points of the crux body (r = 1/3, frame):
three hemispheres H_k = {R(cos a P_k/|P_k|, sin a (cos t, sin t))} (a in [0, 90] deg, t in [0, 360) deg, grid steps DA, DT),
frame |x3| <= 1/2, x4 <= 1/2; optional interior shells (scale factors).  5-colourability by CaDiCaL.
Usage: ucirc3.py DA DT [TOL] [SHELLS comma list] [OFFSET_T]"""
import sys, numpy as np, threading
from pysat.solvers import Cadical153
DA, DT = float(sys.argv[1]), float(sys.argv[2]); TOL = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-9
SH = [float(v) for v in sys.argv[4].split(',')] if len(sys.argv) > 4 and sys.argv[4] else [1.0]
OFF = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
R = 1 / np.sqrt(3); ph = np.radians([0, 120, 240]); Ph = np.stack([np.cos(ph), np.sin(ph)], 1)
pts = []
for k in range(3):
    for a in np.arange(0, 90 + 1e-9, DA):
        for t in (np.arange(0, 360, DT) + OFF if a > 0 else [0.0]):
            ar, tr = np.radians(a), np.radians(t)
            for s in SH:
                pts.append(s * R * np.r_[np.cos(ar) * Ph[k], np.sin(ar) * np.cos(tr), np.sin(ar) * np.sin(tr)])
X = np.array(pts); X = X[(np.abs(X[:, 2]) <= 0.5 + 1e-12) & (X[:, 3] <= 0.5 + 1e-12)]
# dedupe (the b-circle a = 90 is shared by the three hemispheres)
key = np.round(X * 1e9).astype(np.int64); _, idx = np.unique(key, axis=0, return_index=True); X = X[np.sort(idx)]
n = len(X); G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
iu = np.triu_indices(n, 1); m = D2[iu] >= (1 - TOL) ** 2; U, V = iu[0][m], iu[1][m]
P3 = [int(np.argmin(np.sum((X - np.r_[R * Ph[k], 0, 0]) ** 2, 1))) for k in range(3)]
s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
for a in range(n): s.add_clause([var(a, c) for c in range(5)])
for a, b in zip(U, V):
    for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
for c, q in enumerate(P3): s.add_clause([var(q, c)])
tm = threading.Timer(1200, lambda: s.interrupt()); tm.start(); ok = s.solve_limited(expect_interrupt=True); tm.cancel()
print('DA', DA, 'DT', DT, 'shells', SH, 'n', n, 'edges', len(U), {True: '5-colourable', False: 'UNSAT', None: 'TIME'}[ok], flush=True)
