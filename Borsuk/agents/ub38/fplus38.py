#!/usr/bin/env python3
"""fplus38.py (agent ub38): X-free one-sided star capture. For each contact p_a: F_a^side = P(cell of p_a contains a direction of the
FULL feasible partner set {y = p_a + u : |u| = 1, |y| <= R, |y - p_b| <= 1 all b, side*y_4 >= 0}) (sphere AND interior partners),
and the two-sided F_a (no side constraint). Monte Carlo over NH Haar rotations; partner set sampled with NS unit vectors u.
Usage: fplus38.py MODE r NS NH"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, cells
from geo38 import reg_tet, short_vertex
mode, r, NS, NH = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
P = reg_tet(r) if mode == 'reg' else short_vertex(r); R = np.sqrt(r)
rng = np.random.default_rng(5)
res = {}
for a in range(4):
    U = rng.normal(size=(NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    Y = P[a] + U
    ok = ((Y ** 2).sum(1) <= r) & np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
    Yall = Y[ok]
    # also dense sphere partners (boundary), which carry the smallest angles
    c = (2 * r - 1) / (2 * r); pa = P[a] / R
    W = rng.normal(size=(NS, 4)); W -= np.outer(W @ pa, pa); W /= np.linalg.norm(W, axis=1, keepdims=True)
    Ys = R * (c * pa + np.sqrt(1 - c * c) * W); oks = np.all(((Ys[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
    Yall = np.vstack([Yall, Ys[oks]])
    res[a] = Yall
cap = {'both': np.zeros(4), 'plus': np.zeros(4), 'minus': np.zeros(4)}
for s in range(0, NH, 500):
    Qs = haar(min(500, NH - s), rng)
    for a in range(4):
        X = np.vstack([P[a:a + 1], res[a]]); CL = cells(X, Qs)
        same = CL[:, 1:] == CL[:, [0]]
        z = res[a][:, 3]
        cap['both'][a] += same.any(1).sum(); cap['plus'][a] += same[:, z >= 0].any(1).sum(); cap['minus'][a] += same[:, z <= 0].any(1).sum()
for k in cap: cap[k] /= NH
print('mode %s r %.4f: partner samples %s; F_both %s sum %.3f; F_plus %s sum %.3f; F_minus sum %.3f' % (mode, r, [len(res[a]) for a in range(4)],
      np.round(cap['both'], 3), cap['both'].sum(), np.round(cap['plus'], 3), cap['plus'].sum(), cap['minus'].sum()))

