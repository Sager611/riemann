#!/usr/bin/env python3
"""fanY.py (agent crux3): X-dependent fan rule on a given admissible set Y: 5 closed cones from the centre 0 over the Voronoi cells of a
rotated regular simplex (directions g u_1..g u_5); value(g) = max distance of a monochromatic pair; report min over NR random rotations
(and a local refinement).  Usage: fanY.py Y.npy NSUB NR SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
Y = np.load(sys.argv[1])[:, :4]; NSUB, NR, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
if len(Y) > NSUB: Y = Y[rng.choice(len(Y), NSUB, replace=False)]
n = len(Y); nn = (Y * Y).sum(1); D2 = nn[:, None] + nn[None] - 2 * Y @ Y.T; iu = np.triu_indices(n, 1)
keep = D2[iu] >= 0.80 ** 2; A, B, Dp = iu[0][keep], iu[1][keep], np.sqrt(np.maximum(D2[iu][keep], 0))
U = np.eye(5) - 0.2; U = U[:, :4] if False else None
# regular simplex in R^4: 5 unit vectors with pairwise inner product -1/4
V = np.eye(5) - np.full((5, 5), 0.2); Qm, _ = np.linalg.qr(np.c_[np.ones(5), np.eye(5)[:, :4]]); S5 = V @ Qm[:, 1:5]
S5 /= np.linalg.norm(S5, axis=1, keepdims=True)
def randrot():
    M = rng.normal(size=(4, 4)); Qr, Rr = np.linalg.qr(M); return Qr * np.sign(np.diag(Rr))
def value(G):
    lab = np.argmax(Y @ (S5 @ G.T).T, axis=1); same = lab[A] == lab[B]
    return float(Dp[same].max()) if same.any() else 0.0
vals = []; best = (9, None)
for k in range(NR):
    G = randrot(); v = value(G); vals.append(v)
    if v < best[0]: best = (v, G)
print(json.dumps({'Y': sys.argv[1], 'n': n, 'far_pairs_ge_0.8': int(len(A)), 'min_over_rotations': best[0],
                  'quantiles': np.quantile(vals, [0, 0.01, 0.1, 0.5]).round(4).tolist()}), flush=True)
