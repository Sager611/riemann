#!/usr/bin/env python3
"""rows58: completion-simplex Voronoi rule at the n = 5 endpoint. Complete the contact triangle p_0, p_1, p_2 to a regular
5-simplex of edge 1 by a_j = (0, (e + f_j)/sqrt3) (e, f_j orthonormal-ish frame in Pi: e unit, f_j unit at 120 deg in e-perp).
Rule: colour = nearest vertex among the six (Voronoi cells, apex the simplex centre). For a set X and M random frames (Haar
SO(3) on Pi) report the margin of the rule (max monochromatic distance) per frame: min, quantiles, and the fraction of frames with
margin < T for given T.  Usage: complete_rule.py X.npy M SEED T1 [T2..]"""
import sys, json, numpy as np
X = np.load(sys.argv[1]); M = int(sys.argv[2]); seed = int(sys.argv[3]); Ts = [float(a) for a in sys.argv[4:]]
rng = np.random.default_rng(seed); n, D = X.shape; assert D == 5
P = X[:3]
assert np.allclose(np.linalg.norm(P[0] - P[1]), 1) and np.allclose(P[:, 2:], 0)
e0 = np.array([0, 0, 1.0]); F0 = np.array([[np.cos(t), np.sin(t), 0] for t in np.radians([0, 120, 240])])
n2 = (X * X).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0))
marg = []
for it in range(M):
    Q, R_ = np.linalg.qr(rng.normal(size=(3, 3))); Q = Q * np.sign(np.diag(R_))
    A = np.zeros((3, 5)); A[:, 2:] = ((e0 + F0) / np.sqrt(3)) @ Q.T
    V = np.vstack([P, A])
    if it == 0:
        G = ((V[:, None] - V[None]) ** 2).sum(-1); assert np.allclose(G[~np.eye(6, dtype=bool)], 1), G
    lab = np.argmin(((X[:, None, :] - V[None]) ** 2).sum(-1), axis=1)
    m = 0.0
    for k in range(6):
        idx = np.flatnonzero(lab == k)
        if len(idx) > 1: m = max(m, Dm[np.ix_(idx, idx)].max())
    marg.append(m)
marg = np.array(marg)
print(json.dumps({'file': sys.argv[1].split('/')[-1], 'frames': M, 'margin_min': round(float(marg.min()), 4),
                  'quantiles(5,25,50)': np.round(np.quantile(marg, [0.05, 0.25, 0.5]), 4).tolist(),
                  'P(margin < T)': {str(T): round(float((marg < T).mean()), 4) for T in Ts}}))
