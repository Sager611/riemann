#!/usr/bin/env python3
"""P17 sub-problem on Q8 = N(0) (see notes): unit vectors x_q (q in QR) with <x_q,x_q'> = 1/2 on L-edges, >= 1/2 on L-non-edges;
for w in NQR, y_w (= x_w/2): <y_w, x_q> = |y_w|^2 for q in T_w, >= |y_w|^2 otherwise, |y_w|^2 <= 1/4.
FULL = 1 adds the 16 NQR edges |2y_w - 2y_w'|^2 = 1 and the 12 NQR non-edges <= 1.  Vectorised penalty with gradient.
Usage: p17_q8.py STARTS SEED FULL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, numpy as np
from scipy.optimize import minimize
ST, seed, FULL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
N = 17; QR = [1, 2, 4, 8, 9, 13, 15, 16]; NQR = [3, 5, 6, 7, 10, 11, 12, 14]; QRs = set(QR)
adj = lambda a, b: ((b - a) % N) in QRs
LE = np.array([(i, j) for i in range(8) for j in range(i + 1, 8) if adj(QR[i], QR[j])])
LN = np.array([(i, j) for i in range(8) for j in range(i + 1, 8) if not adj(QR[i], QR[j])])
INC = np.array([[1.0 if adj(w, q) else 0.0 for q in QR] for w in NQR])      # 8 x 8: w-row, q-col: 1 if q in T_w
WE = np.array([(i, j) for i in range(8) for j in range(i + 1, 8) if adj(NQR[i], NQR[j])])
WN = np.array([(i, j) for i in range(8) for j in range(i + 1, 8) if not adj(NQR[i], NQR[j])])
def f(z):
    X = z[:32].reshape(8, 4); Y = z[32:].reshape(8, 4)
    gX = np.zeros_like(X); gY = np.zeros_like(Y); v = 0.0
    nx = (X * X).sum(1) - 1; v += (nx ** 2).sum(); gX += 4 * nx[:, None] * X
    ip = (X[LE[:, 0]] * X[LE[:, 1]]).sum(1) - 0.5; v += (ip ** 2).sum()
    np.add.at(gX, LE[:, 0], 2 * ip[:, None] * X[LE[:, 1]]); np.add.at(gX, LE[:, 1], 2 * ip[:, None] * X[LE[:, 0]])
    ipn = np.minimum((X[LN[:, 0]] * X[LN[:, 1]]).sum(1) - 0.5, 0); v += (ipn ** 2).sum()
    np.add.at(gX, LN[:, 0], 2 * ipn[:, None] * X[LN[:, 1]]); np.add.at(gX, LN[:, 1], 2 * ipn[:, None] * X[LN[:, 0]])
    yy = (Y * Y).sum(1)                      # 8
    G = Y @ X.T - yy[:, None]                 # 8 x 8 (w, q)
    R = np.where(INC > 0, G, np.minimum(G, 0)); v += (R ** 2).sum()
    gY += 2 * (R @ X) - 4 * R.sum(1)[:, None] * Y; gX += 2 * (R.T @ Y)
    over = np.maximum(yy - 0.25, 0); v += (over ** 2).sum(); gY += 4 * over[:, None] * Y
    if FULL:
        Dv = Y[WE[:, 0]] - Y[WE[:, 1]]; s = 4 * (Dv * Dv).sum(1) - 1; v += (s ** 2).sum()
        gg = 16 * s[:, None] * Dv; np.add.at(gY, WE[:, 0], gg); np.add.at(gY, WE[:, 1], -gg)
        Dn = Y[WN[:, 0]] - Y[WN[:, 1]]; sn = np.maximum(4 * (Dn * Dn).sum(1) - 1, 0); v += (sn ** 2).sum()
        gg = 16 * sn[:, None] * Dn; np.add.at(gY, WN[:, 0], gg); np.add.at(gY, WN[:, 1], -gg)
    return v, np.concatenate([gX.ravel(), gY.ravel()])
best = (np.inf, None)
for t in range(ST):
    e = rng.normal(size=4); e /= np.linalg.norm(e)
    X0 = e + rng.normal(size=(8, 4)) * rng.uniform(0.2, 0.6); Y0 = 0.4 * e + rng.normal(size=(8, 4)) * 0.2
    r = minimize(f, np.concatenate([X0.ravel(), Y0.ravel()]), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-14, 'ftol': 1e-16})
    if r.fun < best[0]: best = (r.fun, r.x)
print(json.dumps({'full': FULL, 'starts': ST, 'min_penalty': best[0]}))
np.save((_paths_os.path.join(_paths_tmp(), 'p17_q8_best_%d.npy')) % FULL, best[1])
