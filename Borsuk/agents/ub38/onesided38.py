#!/usr/bin/env python3
"""onesided38.py (agent ub38): full one-sided partner regions of four contacts. For each contact the feasible partner set
F_a = {p_a + u : |u| = 1, |p_a + u| <= R, |p_a + u - p_b| <= 1, y_4 >= z0}; reports pairwise max distances inside/between regions,
the X-free one-sided capture (all of F_a) and E_1 of X = contacts + union of F_a trimmed to diameter <= 1 (greedy, most conflicts).
Usage: onesided38.py MODE r z0 NS NH"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, cells
from geo38 import reg_tet, short_vertex
mode, r, z0, NS, NH = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
P = reg_tet(r) if mode == 'reg' else short_vertex(r); R = np.sqrt(r)
rng = np.random.default_rng(11)
regs = []; own = []
for a in range(4):
    U = rng.normal(size=(NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Y = P[a] + U
    c = (2 * r - 1) / (2 * r); pa = P[a] / R
    W = rng.normal(size=(NS, 4)); W -= np.outer(W @ pa, pa); W /= np.linalg.norm(W, axis=1, keepdims=True)
    Y = np.vstack([Y, R * (c * pa + np.sqrt(1 - c * c) * W)])
    ok = ((Y ** 2).sum(1) <= r + 1e-12) & np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1) & (Y[:, 3] >= z0)
    regs.append(Y[ok]); own += [a] * int(ok.sum())
for a in range(4):
    for b in range(a, 4):
        print('  max dist F%d-F%d: %.4f' % (a, b, np.sqrt(((regs[a][:, None] - regs[b][None]) ** 2).sum(-1)).max()))
Y = np.vstack(regs); own = np.array(own)
def e1(Y, own, NH, seed):
    rg = np.random.default_rng(seed); X = np.vstack([P, Y]); I = own; J = np.arange(4, len(X)); E = 0.0
    for s in range(0, NH, 500):
        Qs = haar(min(500, NH - s), rg); CL = cells(X, Qs); same = CL[:, I] == CL[:, J]
        for k in range(5): E += (same & (CL[:, J] == k)).any(1).sum()
    return E / NH
print('mode %s r %.4f z0 %.3f: X-free one-sided union (all F_a, ignoring diameter) E = %.4f, points %d' % (mode, r, z0, e1(Y, own, NH, 1), len(Y)))
while True:
    D2 = ((Y[:, None] - Y[None]) ** 2).sum(-1); cnt = (D2 > 1 + 1e-12).sum(1)
    if cnt.max() == 0: break
    k = np.argmax(cnt); Y = np.delete(Y, k, 0); own = np.delete(own, k)
print('  trimmed to diameter <= 1: points %d (per contact %s), E_1 = %.4f' % (len(Y), np.bincount(own, minlength=4), e1(Y, own, NH, 2)))
np.save((_paths_os.path.join(_paths_tmp(), 'ub38_onesided_%s_%s.npy')) % (mode, r), np.hstack([np.vstack([P, Y]), np.r_[-np.ones(4), own][:, None]]))

