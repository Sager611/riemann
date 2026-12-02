#!/usr/bin/env python3
"""dense3.py - can all three partner shadows be 90-degree-dense?  (agent crux; spherical crux, sph Lemma Tri120)
Partners of contact k lie on S_k (2-sphere over the opposite edge); a point of S_k = (edge position t, b-angle psi).
Grid: NT edge positions, NA angles.  Variables: point present.  Constraints: all present points pairwise at distance <= 1
(exact formula), and for every k and every half-open quarter [alpha, alpha + 90) (alpha on the angle grid) some present partner
of contact k has its b-angle in it.  SAT = a configuration with three dense shadows exists (on the grid).
Usage: dense3.py NT NA [TOL]"""
import sys, numpy as np, itertools, time
from pysat.solvers import Cadical153
NT, NA = int(sys.argv[1]), int(sys.argv[2]); TOL = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-9
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros(3), np.zeros(3)]
import os
if os.environ.get('GEOM'):
    g = np.geomspace(float(os.environ['GEOM']), 0.5, NT // 2); ts = np.unique(np.r_[g, 1 - g])
else: ts = (np.arange(NT) + 0.5) / NT
NT = len(ts); ps = np.arange(NA) * 2 * np.pi / NA
pts = []; meta = []
for k in range(3):
    i, j = [m for m in range(3) if m != k]
    for t in ts:
        a = (1 - t) * P[i, :2] + t * P[j, :2]; bb = np.sqrt(max(1 / 3 - a @ a, 0))
        for ia, p in enumerate(ps):
            pts.append(np.r_[a, bb * np.cos(p), bb * np.sin(p)]); meta.append((k, t, ia))
X = np.array(pts); n = len(X)
assert np.allclose(np.sum((X - np.repeat(P, NT * NA, axis=0)) ** 2, 1), 1)   # partner check: |x - p_k| = 1
G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
iu = np.triu_indices(n, 1); bad = D2[iu] > 1 + TOL
s = Cadical153(); var = lambda v: v + 1
for a_, b_ in zip(iu[0][bad], iu[1][bad]): s.add_clause([-var(int(a_)), -var(int(b_))])
q = NA // 4
for k in range(3):
    base = k * NT * NA
    for al in range(NA):
        cl = [var(base + it * NA + ((al + d) % NA)) for it in range(NT) for d in range(q)]
        s.add_clause(cl)
t0 = time.time(); ok = s.solve()
print('NT', NT, 'NA', NA, 'points', n, 'incompatible pairs', int(bad.sum()), 'SAT' if ok else 'UNSAT', round(time.time() - t0, 1), 's')
if ok:
    m = set(l for l in s.get_model() if l > 0)
    for k in range(3):
        sel = [(round(meta[v][1], 3), int(round(np.degrees(ps[meta[v][2]])))) for v in range(n) if var(v) in m and meta[v][0] == k]
        print('contact', k, len(sel), sel[:40])
