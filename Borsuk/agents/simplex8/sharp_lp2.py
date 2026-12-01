#!/usr/bin/env python3
"""simplex8: first-order sharpness at p* with the integer box bound N <= max_k min(k t, (8-k) delta)
(near p*: min(4t, 4 delta)), plus N <= N1 = sqrt(2(A(t)-2 delta)).  n options: n1 = -(2/3)a - 2b, 4a, 4b."""
import numpy as np, json
from scipy.optimize import linprog
def nopts(prime):
    o = 2 if prime else 0; out = []
    v = np.zeros(4); v[o] = -2 / 3; v[o + 1] = -2; out.append(v)
    v = np.zeros(4); v[o] = 4; out.append(v)
    v = np.zeros(4); v[o + 1] = 4; out.append(v)
    return out
E = np.eye(4)
base = -6 * (E[0] + E[2]) - 18 * (E[1] + E[3])
first = [E[2] + n / 4 for n in nopts(False)] + [E[1] + n / 4 for n in nopts(True)]
second = [E[0] + n / 4 for n in nopts(True)] + [E[3] + n / 4 for n in nopts(False)]
G = np.array([18 * f + 18 * s + base for f in first for s in second])
best = -1e9; arg = None
for m in range(4):
    for sg in (1, -1):
        c = np.r_[np.zeros(4), -1.0]; Aub = np.c_[-G, np.ones(len(G))]; bub = np.zeros(len(G))
        bounds = [(-1, 1)] * 4 + [(None, None)]; bounds[m] = (sg, sg)
        r = linprog(c, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
        if r.status == 0 and -r.fun > best: best = -r.fun; arg = r.x[:4].tolist()
print(json.dumps({'pieces': len(G), 'max_min_piece_on_cube_surface': best, 'argmax_d': arg}))
