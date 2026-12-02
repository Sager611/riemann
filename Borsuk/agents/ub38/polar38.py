#!/usr/bin/env python3
"""polar38.py (agent ub38): 'polar star' sets. Four contacts (regular tetrahedron or short-edge vertex) at r; X = contacts +
sphere partner points y in S(p_a,1) cap S(0,R) within 1 of all contacts and with y_4 >= z0 (one pole side). Trims to diameter <= 1
(greedy removal of the point with most violations) and estimates E_1 (hub-partner pairs = unit pairs) on NH Haar rotations.
Usage: polar38.py MODE r z0 NS NH"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, cells
from geo38 import reg_tet, short_vertex, weights, partner_sphere
mode, r, z0, NS, NH = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
P = reg_tet(r) if mode == 'reg' else short_vertex(r)
rng = np.random.default_rng(3)
Ys, own = [], []
for a in range(4):
    Y = partner_sphere(P, a, r, NS, rng); Y = Y[Y[:, 3] >= z0]; Ys.append(Y); own += [a] * len(Y)
Y = np.vstack(Ys); own = np.array(own)
# trim to diameter <= 1
while True:
    D2 = ((Y[:, None] - Y[None]) ** 2).sum(-1); V = (D2 > 1 + 1e-12)
    cnt = V.sum(1)
    if cnt.max() == 0: break
    k = np.argmax(cnt); Y = np.delete(Y, k, 0); own = np.delete(own, k)
X = np.vstack([P, Y]); n = len(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); assert D.max() <= 1 + 1e-9
I = own.copy(); J = np.arange(4, n)
E = 0.0; star = np.zeros(4)
for s in range(0, NH, 1000):
    Qs = haar(min(1000, NH - s), rng); CL = cells(X, Qs)
    same = CL[:, I] == CL[:, J]
    for k in range(5): E += (same & (CL[:, J] == k)).any(1).sum()
    for a in range(4): star[a] += (same[:, own == a]).any(1).sum()
print('mode %s r %.4f z0 %.3f: partners %s (of %d sampled per contact), E_1 = %.4f, stars %s, weights %s' % (
    mode, r, z0, np.bincount(own, minlength=4), NS, E / NH, np.round(star / NH, 4), np.round(weights(P), 3)))

