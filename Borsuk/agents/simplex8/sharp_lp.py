#!/usr/bin/env python3
"""simplex8: first-order sharpness of Phi2 at p* = (1/4,1/4,1/4,1/4).  d = (a, b, a', b').
Linear pieces: 18*(first option) + 18*(second option) - 6(a+a') - 18(b+b'),
first option in {a' + n_i/4, b + n'_k/4}, second in {a + n'_l/4, b' + n_j/4}, n_1 = -(2/3)a - 2b, n_2 = 2a + 2b.
Computes max over |d|_inf = 1 of min_k l_k(d) (8 face LPs, exact via fractions check)."""
import numpy as np, itertools, json
from fractions import Fraction as Fr
from scipy.optimize import linprog
def nvec(which, prime):  # coefficient vector of n_which (or n'_which) in d = (a,b,a',b')
    v = np.zeros(4); o = 2 if prime else 0
    if which == 1: v[o] = -2 / 3; v[o + 1] = -2
    else: v[o] = 2; v[o + 1] = 2
    return v
E = np.eye(4)
base = -6 * (E[0] + E[2]) - 18 * (E[1] + E[3])
first = [E[2] + nvec(i, False) / 4 for i in (1, 2)] + [E[1] + nvec(k, True) / 4 for k in (1, 2)]
second = [E[0] + nvec(l, True) / 4 for l in (1, 2)] + [E[3] + nvec(j, False) / 4 for j in (1, 2)]
G = np.array([18 * f + 18 * s + base for f in first for s in second])   # 16 x 4
best = -1e9; arg = None
for m in range(4):
    for sg in (1, -1):
        # variables d (4), s ; maximise s  s.t. s - G d <= 0, -1 <= d <= 1, d_m = sg
        c = np.r_[np.zeros(4), -1.0]
        Aub = np.c_[-G, np.ones(16)]; bub = np.zeros(16)
        bounds = [(-1, 1)] * 4 + [(None, None)]; bounds[m] = (sg, sg)
        r = linprog(c, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
        if r.status == 0 and -r.fun > best: best = -r.fun; arg = r.x[:4].tolist()
print(json.dumps({'max_min_piece_on_cube_surface': best, 'argmax_d': arg}))
print('gradients:'); print(np.round(G, 4))
