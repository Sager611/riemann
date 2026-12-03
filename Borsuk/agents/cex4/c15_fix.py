#!/usr/bin/env python3
"""cex4: make the perturbed C15* (all six pole partners z_ij, c15_perturb.py MODE all) ADMISSIBLE below r = 1/3 by rotating the
partner directions w_ij inside the lens of y_i as little as possible (SLSQP: minimise the summed squared deviation from the target
directions (y_i − y_j)/|y_i − y_j| subject to all pairwise distances <= 1 and |z| <= R), then save the configuration for nc_scan.py.
Usage: c15_fix.py r OUT.npy"""
import sys, numpy as np
from scipy.optimize import minimize
r_, OUT = float(sys.argv[1]), sys.argv[2]; R = np.sqrt(r_)
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
B = [np.array([0, 0, np.cos(np.radians(120 * i)), np.sin(np.radians(120 * i))]) for i in range(3)]
a = min(0.5, np.sqrt(max(0.0, 1 - 1 / (4 * r_))))
base = [R * PH[k] for k in range(3)] + [R * b for b in B]
for i in range(3):
    for k in range(3):
        u = -a * PH[k] + np.sqrt(1 - a * a) * B[i]; base.append(R * B[i] - u)
base = np.array(base)
pairs = [(i, j) for i in range(3) for j in range(3) if i != j]
tgt = {(i, j): (B[i] - B[j]) / np.linalg.norm(B[i] - B[j]) for i, j in pairs}
def zs(v):
    W = v.reshape(6, 4); W = W / np.linalg.norm(W, axis=1, keepdims=True)
    return np.array([R * B[i] - W[t] for t, (i, j) in enumerate(pairs)]), W
def allpts(v): Z, _ = zs(v); return np.vstack([base, Z])
def cons(v):
    X = allpts(v); D2 = ((X[:, None] - X[None]) ** 2).sum(2); a_, b_ = np.triu_indices(len(X), 1)
    Z, W = zs(v)
    return np.concatenate([1 - D2[a_, b_], r_ - (Z * Z).sum(1)])
def obj(v):
    _, W = zs(v); return sum(((W[t] - tgt[p]) ** 2).sum() for t, p in enumerate(pairs))
v0 = np.concatenate([tgt[p] for p in pairs])
res = minimize(obj, v0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 2000, 'ftol': 1e-15})
X = allpts(res.x); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); _, W = zs(res.x)
dev = [np.degrees(np.arccos(np.clip(W[t] @ tgt[p], -1, 1))) for t, p in enumerate(pairs)]
print('r %.4f  success %s  max dist %.10f  max |z|^2 - r %.2e  deviations from targets (deg) %s' % (r_, res.success, D.max(), max((X * X).sum(1) - r_), np.round(dev, 3)))
np.save(OUT, X)
