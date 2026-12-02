#!/usr/bin/env python3
"""dense3b.py - Lemma D3 with BULGE neighbours: neighbours y of contact k with mu_k(y) = -delta (delta = r - |y|^2 >= 0),
other barycentrics (1 + delta)(1 - t), (1 + delta) t, |nu|^2 = 1 - 2 delta - |mu|^2 (w-coordinates, PAIR.md).  Grid over
(t, delta, psi); SAT = three dense shadows (every half-open quarter hit, for each contact) with all pairs at distance <= 1.
Optional NUMIN: only neighbours with |b| >= NUMIN count for density (near-planar ones may still be present).
Usage: dense3b.py NT NA DELTAS(comma) [NUMIN]"""
import sys, numpy as np, time
from pysat.solvers import Cadical153
NT, NA = int(sys.argv[1]), int(sys.argv[2]); DL = [float(v) for v in sys.argv[3].split(',')]; NUMIN = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0; KAPPA = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0   # count only |nu| >= KAPPA * delta
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]
import os
TMIN = float(os.environ.get('TMIN', '0'))
ts = TMIN + (1 - 2 * TMIN) * (np.arange(NT) + 0.5) / NT; ps = np.arange(NA) * 2 * np.pi / NA
pts = []; meta = []
for k in range(3):
    i, j = [m for m in range(3) if m != k]
    for t in ts:
        for d in DL:
            mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t
            nu2 = 1 - 2 * d - mu @ mu
            if nu2 <= 1e-9: continue
            a = mu @ P2; bb = np.sqrt(nu2 / 2)
            for ia, p in enumerate(ps):
                x = np.r_[a, bb * np.cos(p), bb * np.sin(p)]; pts.append(x); meta.append((k, t, d, ia, np.sqrt(nu2 / 2)))
X = np.array(pts); n = len(X); P4 = np.c_[P2, np.zeros((3, 2))]
chk = [abs(np.sum((X[v] - P4[meta[v][0]]) ** 2) - 1) for v in range(n)]; assert max(chk) < 1e-9, max(chk)
assert np.all(np.sum(X ** 2, 1) <= 1 / 3 + 1e-12) and np.all(np.sum((X[:, None] - P4[None]) ** 2, 2) <= 1 + 1e-9)
G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
iu = np.triu_indices(n, 1); bad = D2[iu] > 1 + 1e-9
s = Cadical153(); var = lambda v: v + 1
for a_, b_ in zip(iu[0][bad], iu[1][bad]): s.add_clause([-var(int(a_)), -var(int(b_))])
q = NA // 4
for k in range(3):
    for al in range(NA):
        cl = [var(v) for v in range(n) if meta[v][0] == k and meta[v][4] >= NUMIN and np.sqrt(2) * meta[v][4] >= KAPPA * meta[v][2] and ((meta[v][3] - al) % NA) < q]
        s.add_clause(cl)
t0 = time.time(); ok = s.solve()
print('NT', NT, 'NA', NA, 'deltas', DL, 'NUMIN', NUMIN, 'points', n, 'incompatible', int(bad.sum()), 'SAT' if ok else 'UNSAT', round(time.time() - t0, 1), 's')
if ok:
    m = set(l for l in s.get_model() if l > 0)
    if os.environ.get('SAVE'): np.save(os.environ['SAVE'], np.r_[np.c_[P2, np.zeros((3, 2))], X[[v for v in range(n) if var(v) in m]]])
    for k in range(3):
        sel = [(round(meta[v][1], 3), meta[v][2], int(round(np.degrees(ps[meta[v][3]]))), round(meta[v][4], 3)) for v in range(n) if var(v) in m and meta[v][0] == k]
        print('contact', k, len(sel), sel[:30])
        q_ = [z for z in sel if z[3] * np.sqrt(2) >= KAPPA * z[1] and z[3] >= NUMIN]
        from collections import Counter
        print('   counting', len(q_), 'by (t, delta):', dict(Counter((z[0], z[1]) for z in q_)))
