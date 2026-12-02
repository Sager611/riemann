#!/usr/bin/env python3
"""cex4: explicit D6-symmetric configuration defeating TRI2 for ONE labelling (p, q) at every rotation (deformed polar model,
two hexagonal slices).  Facets (y in N(p)): shallow g = unit at 60k deg (a = 0); deep g = (sqrt3/2) unit at 30 + 60k (a = 1/(2 sqrt3)).
Points (z in N(q)): height-0 c = (2/sqrt3) unit at 30 + 60k (b = 0); deep c = unit at 60k (b = 1/(2 sqrt3)).
Every c is incident to three facets (g.c = 1 - 3ab).  Lift to crux points, verify admissibility, edges, TRI2 per labelling.
Usage: hexblock.py [ROT_DEG]"""
import sys, json, itertools, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from sym_tri2 import adj, tri2_choice
rot = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def u(deg): t = np.radians(deg + rot); return np.array([np.cos(t), np.sin(t)])
def lift(v, a, side):
    n2 = v @ v; A = 1 / (1 + (n2 / 2 + 3 * a * a) / (1 - 3 * a)); d = a * A
    mu = np.array([-d, 1 + 2 * d - A, A - d]) if side == 'p' else np.array([1 + 2 * d - A, -d, A - d])
    nu = A * v if side == 'p' else -A * v
    return np.r_[mu @ P2, nu / np.sqrt(2)]
s3 = np.sqrt(3); ad = 1 / (2 * s3)
Y = [lift(u(60 * k), 0.0, 'p') for k in range(6)] + [lift((s3 / 2) * u(30 + 60 * k), ad, 'p') for k in range(6)]
Z = [lift((2 / s3) * u(30 + 60 * k), 0.0, 'q') for k in range(6)] + [lift(u(60 * k), ad, 'q') for k in range(6)]
X = np.vstack([P] + [y[None] for y in Y] + [z[None] for z in Z])
A, D2 = adj(X, 1e-9); D = np.sqrt(D2)
print(json.dumps({'N': len(X), 'max_dist': float(D.max()), 'max_r2_excess': float((X * X).sum(1).max() - 1 / 3), 'edges': int(A.sum() // 2),
                  'cross_edges': int(A[3:15, 15:].sum())}))
# TRI2 per labelling
b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360; n = len(X)
crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + list(np.arange(0, 360, 0.5))))
for p_, q_ in itertools.permutations(range(3), 2):
    r_ = 3 - p_ - q_; free = []
    for al in crit:
        quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
        for jq in (1, 2, 3):
            col = np.where(quarter >= 0, quarter, -1); col[p_] = 0; col[q_] = jq; col[r_] = 4
            for k, jj in ((p_, 0), (q_, jq)):
                for y in np.flatnonzero(A[k]):
                    if y > 2 and quarter[y] == jj: col[y] = 4
            fr = [c for c in range(4) if c not in (0, jq)][0]; col[(quarter < 0) & (np.arange(n) > 2)] = fr
            if not np.any(A & (col[:, None] == col[None])): free.append((round(float(al), 3), jq))
    print('labelling', (p_, q_), 'free choices:', len(free), free[:4])
np.save('Borsuk/agents/cex4/out/hexblock_X.npy', X)
