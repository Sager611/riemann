#!/usr/bin/env python3
"""Lemma 2' (non-spherical edge-plane projection), reduced 2D form.
W = R^2 (plane of 0, p, q), p = (-1/2, h), q = (1/2, h), m = (0, h), h = sqrt(r - 1/4), |p| = |q| = sqrt r.
g(z) = min(r - |z|^2, 1 - |z - p|^2, 1 - |z - q|^2)   (largest |pi|^2 of a point of Omega_pq above z)
admissible(z): g(z) >= max(0, 1/4 - |z - m|^2)          (some point above z lies outside the open ball B(m, 1/2))
Claim: F(z, w) = |z - w|^2 + g(z) + g(w) <= 1 for admissible z, w.   Usage: lemma2_2d.py r NSTART SEED [EXCL]"""
import sys, json, numpy as np
from scipy.optimize import minimize
r, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); EXCL = int(sys.argv[4]) if len(sys.argv) > 4 else 1
h = np.sqrt(r - 0.25); p = np.array([-0.5, h]); q = np.array([0.5, h]); m = np.array([0, h])
rng = np.random.default_rng(seed)
def g3(z): return np.array([r - z @ z, 1 - (z - p) @ (z - p), 1 - (z - q) @ (z - q)])
def F(v):
    z, w = v[:2], v[2:]; return (z - w) @ (z - w) + g3(z).min() + g3(w).min()
# smooth formulation: variables z, w, gz, gw ; maximise |z-w|^2 + gz + gw s.t. gz <= each of g3(z), gz >= 0, gz >= 1/4 - |z-m|^2 (if EXCL)
def cons(v):
    z, w, gz, gw = v[:2], v[2:4], v[4], v[5]
    out = [g3(z) - gz, g3(w) - gw, [gz, gw]]
    if EXCL: out.append([gz - (0.25 - (z - m) @ (z - m)), gw - (0.25 - (w - m) @ (w - m))])
    return np.concatenate([np.atleast_1d(o) for o in out])
best = (-9, None)
for s in range(NS):
    v0 = np.r_[rng.uniform(-0.7, 0.7, 4), rng.uniform(0, 0.3, 2)]
    res = minimize(lambda v: -((v[:2] - v[2:4]) @ (v[:2] - v[2:4]) + v[4] + v[5]), v0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 500, 'ftol': 1e-14})
    v = res.x
    if cons(v).min() > -1e-9 and -res.fun > best[0]: best = (-res.fun, v)
v = best[1]
print(json.dumps({'r': r, 'excl': EXCL, 'maxF': round(float(best[0]), 8), 'z': np.round(v[:2], 4).tolist(), 'w': np.round(v[2:4], 4).tolist(), 'gz_gw': np.round(v[4:], 4).tolist(), 'p': np.round(p, 4).tolist()}))
