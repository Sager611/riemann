#!/usr/bin/env python3
"""fitpow.py (agent crux3): fit a power diagram (multiclass linear classifier on x in R^4) to a sampled 5-colouring,
then evaluate the power-diagram cells' diameters on the outer body (multistart SLSQP) and refine (Nelder-Mead on the
20 affine parameters, minimising the max cell diameter).  Usage: fitpow.py INST.json COL.npy NS [refine]"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
NS = int(sys.argv[3]); P = np.array(inst['centers']); r = inst['r']; ZT = 0.5; rng = np.random.default_rng(0)
# softmax regression by gradient descent (no sklearn dependency)
Xf = np.c_[Z, np.ones(len(Z))]; Y = np.eye(5)[zc]
W = np.zeros((5, 5)); lr = 0.5
for it in range(4000):
    S = Xf @ W.T; S -= S.max(1, keepdims=True); E = np.exp(S); Pr = E / E.sum(1, keepdims=True)
    G = (Pr - Y).T @ Xf / len(Z) + 1e-4 * W
    W -= lr * G
    if it % 1000 == 0: lr *= 0.7
acc = np.mean(np.argmax(Xf @ W.T, 1) == zc)
print('linear (power-diagram) fit accuracy', round(float(acc), 4))
def omega(v): return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), ZT - v[3]]
def cell_cons(v, k, W):
    sk = W[k] @ np.r_[v, 1]; return np.array([sk - W[j] @ np.r_[v, 1] for j in range(5) if j != k])
def cell_diam(k, W, ns):
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[omega(z[:4]), omega(z[4:]), cell_cons(z[:4], k, W), cell_cons(z[4:], k, W)]}]
    best = 0.0
    pts = Z[zc == k] if np.any(zc == k) else Z
    for _ in range(ns):
        i, j = rng.integers(len(pts), size=2); z0 = np.r_[pts[i], pts[j]] + 0.01 * rng.normal(size=8)
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, -res.fun)
    return np.sqrt(best)
def maxdiam(Wf, ns): return max(cell_diam(k, Wf.reshape(5, 5), ns) for k in range(5))
vals = [cell_diam(k, W, NS) for k in range(5)]
print('fitted power diagram cell diameters', [round(v, 4) for v in vals], flush=True)
if sys.argv[-1] == 'refine':
    res = minimize(lambda w: maxdiam(w, max(6, NS // 3)), W.ravel(), method='Nelder-Mead', options={'maxfev': 600, 'xatol': 1e-4, 'fatol': 1e-5})
    W2 = res.x.reshape(5, 5); vals = [cell_diam(k, W2, NS) for k in range(5)]
    print('refined cell diameters', [round(v, 4) for v in vals]); np.save(sys.argv[2].replace('.npy', '_pow.npy'), W2)
