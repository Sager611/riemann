#!/usr/bin/env python3
"""onesided38b.py (agent ub38): dense full one-sided polar-star sets (memory-light). Contacts: four (reg|short) or five (reg + light
north contact, MODE=reg5:lam5). X = contacts + feasible partners p_a + u (sphere and interior) on the side y_4 >= z0, trimmed to
diameter <= 1 (chunked greedy). Reports E_1 (union per cell), sum of per-star captures, P(good) on NH Haar rotations.
Usage: onesided38b.py MODE r z0 NS NH [save.npy]"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, cells
from geo38 import reg_tet, short_vertex, weights
mode, r, z0, NS, NH = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
R = np.sqrt(r)
if mode.startswith('reg5'):
    lam5 = float(mode.split(':')[1]); eps = lam5 / (1 - lam5)
    T = reg_tet(1.0)[:, :3]
    P = np.vstack([np.hstack([T * np.sqrt(1 - eps ** 2), -eps * np.ones((4, 1))]), [[0, 0, 0, 1]]]) * R
else:
    P = reg_tet(r) if mode == 'reg' else short_vertex(r)
m = len(P); assert np.allclose((P ** 2).sum(1), r)
lam = weights(P); assert lam.min() > 0, lam
rng = np.random.default_rng(11)
Ys, own = [], []
c = (2 * r - 1) / (2 * r)
for a in range(m):
    U = rng.normal(size=(NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Y = P[a] + U
    pa = P[a] / R; W = rng.normal(size=(NS, 4)); W -= np.outer(W @ pa, pa); W /= np.linalg.norm(W, axis=1, keepdims=True)
    Y = np.vstack([Y, R * (c * pa + np.sqrt(1 - c * c) * W)])
    ok = ((Y ** 2).sum(1) <= r + 1e-12) & (Y[:, 3] >= z0)
    for b in range(m): ok &= ((Y - P[b]) ** 2).sum(1) <= 1 + 1e-12
    Ys.append(Y[ok]); own += [a] * int(ok.sum())
Y = np.vstack(Ys); own = np.array(own)
def conflicts(Y):
    n = len(Y); cnt = np.zeros(n, int); nY = (Y ** 2).sum(1)
    for s in range(0, n, 400):
        D2 = nY[s:s + 400, None] + nY[None] - 2 * Y[s:s + 400] @ Y.T
        cnt[s:s + 400] = (D2 > 1 + 1e-9).sum(1)
    return cnt
cnt = conflicts(Y)
while cnt.max() > 0:
    # remove the worst batch: points with the max count (one at a time is exact greedy; batch of the top few for speed)
    k = np.argmax(cnt); Y = np.delete(Y, k, 0); own = np.delete(own, k); cnt = conflicts(Y) if len(Y) < 3000 or cnt.max() > 50 else conflicts(Y)
X = np.vstack([P, Y]); I = own; J = np.arange(m, len(X))
E = 0.0; stars = np.zeros(m); good = 0
rg = np.random.default_rng(2)
for s in range(0, NH, 250):
    Qs = haar(min(250, NH - s), rg); CL = cells(X, Qs); same = CL[:, I] == CL[:, J]
    bad = np.zeros((len(Qs), 5), bool)
    for k in range(5): bad[:, k] = (same & (CL[:, J] == k)).any(1)
    E += bad.sum(); good += (~bad.any(1)).sum()
    for a in range(m): stars[a] += same[:, own == a].any(1).sum()
print('mode %s r %.4f z0 %.3f NS %d: weights %s, points %d per contact %s, E_1 = %.4f, sum stars %.4f %s, P_good %.3f' % (
    mode, r, z0, NS, np.round(lam, 3), len(Y), np.bincount(own, minlength=m), E / NH, stars.sum() / NH, np.round(stars / NH, 3), good / NH))
if len(sys.argv) > 6: np.save(sys.argv[6], np.hstack([X, np.r_[-np.ones(m), own][:, None]]))

