#!/usr/bin/env python3
"""rows58 UB constants (numerical, Monte Carlo): for the central fan of a random regular simplex in R^n
 p_n(theta) = P(two directions at angle theta lie in one cell)            (single-pair capture)
 q_n(theta) = P(the cell of a uniform direction d contains a direction at angle >= theta from d)   (full-star capture)
q via NNLS projection of -d onto the cell cone (max angle = arccos(-|proj|) if proj != 0, else < 90 deg).
Usage: ub_const.py n SAMPLES SEED"""
import sys, json, math
import numpy as np
from scipy.optimize import nnls

n, S, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = n + 1
rng = np.random.default_rng(seed)
E = np.eye(N) - 1.0 / N
U, s, Vt = np.linalg.svd(E)
V = U[:, :n] * s[:n]; V /= np.linalg.norm(V, axis=1, keepdims=True)    # unit vertices, rows
angles = [95, 97.18, 98.21, 99.59, 101.54, 104.48, 109.47, 115, 120, 125, 130, 135, 140]
# p_n(theta)
d = rng.normal(size=(S, n)); d /= np.linalg.norm(d, axis=1, keepdims=True)
w = rng.normal(size=(S, n)); w -= (w * d).sum(1, keepdims=True) * d; w /= np.linalg.norm(w, axis=1, keepdims=True)
cd = np.argmax(d @ V.T, axis=1)
p = {}
for th in angles:
    t = math.radians(th)
    y = math.cos(t) * d + math.sin(t) * w
    p[th] = float((np.argmax(y @ V.T, axis=1) == cd).mean())
# q_n(theta): max angle within own cell
S2 = min(S, 200000)
maxang = np.empty(S2)
for i in range(S2):
    k = cd[i]
    A = -np.delete(V, k, axis=0).T          # generators w_a = -v_a, columns
    coef, res = nnls(A, -d[i])
    proj = A @ coef
    nr = np.linalg.norm(proj)
    maxang[i] = math.degrees(math.acos(max(-1.0, -nr))) if nr > 1e-12 else 0.0
q = {th: float((maxang >= th).mean()) for th in angles}
print(json.dumps({'n': n, 'samples_p': S, 'samples_q': S2, 'p': p, 'q': q, 'maxang_max': float(maxang.max())}))
