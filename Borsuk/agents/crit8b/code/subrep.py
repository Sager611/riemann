#!/usr/bin/env python3
"""Numerical test: subspace orthogonal representation of a graph G: m-dim subspaces Y_v of R^D with Y_v ⊥ Y_w on edges.
penalty = sum_edges ||Q_v^T Q_w||_F^2 with Q_v = orthonormalised (polar) frames.  Optional handle: all frame vectors have
the same inner product h with e = e_D (penalty term), and non-obtuse: all inner products >= 0 between different blocks.
Usage: subrep.py GRAPH.jsonl m D STARTS SEED [--handle] [--nonobtuse]"""
import sys, json, numpy as np
from scipy.optimize import minimize
fn, m, D, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
HANDLE = '--handle' in sys.argv; NONOBT = '--nonobtuse' in sys.argv
rec = json.loads(open(fn).readline()); n = rec['nv']; E = np.array(rec['edges'])
A = np.zeros((n, n), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T
rng = np.random.default_rng(seed)
NV = n * m
blk = np.arange(NV) // m
EA = A[blk[:, None], blk[None, :]]            # vector pairs in adjacent blocks
NB = (~A[blk[:, None], blk[None, :]]) & (blk[:, None] != blk[None, :])
def f(z):
    Z = z.reshape(NV, D)
    # penalty for non-orthonormal frames + orthogonality across edges (+ handle, nonobtuse)
    G = Z @ Z.T
    val = 0.0; g = np.zeros_like(Z)
    same = (blk[:, None] == blk[None, :])
    Rs = np.where(same, G - np.eye(NV), 0.0)
    Re = np.where(EA, G, 0.0)
    R = Rs + Re
    if NONOBT:
        R = R + np.where(NB, np.minimum(G, 0.0), 0.0)
    val += 0.5 * np.sum(R * R); g += 2 * R @ Z
    if HANDLE:
        h = Z[:, -1]; hm = h.mean(); dv = h - hm
        val += 0.5 * np.sum(dv * dv) * 10
        gh = np.zeros_like(Z); gh[:, -1] = 10 * dv; g += gh
    return val, g.ravel()
best = (np.inf, None); vals = []
for s in range(starts):
    Z0 = rng.normal(size=(NV, D)) / np.sqrt(D)
    r = minimize(f, Z0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-14})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
vals.sort()
out = {'graph': rec.get('name'), 'm': m, 'D': D, 'handle': HANDLE, 'nonobtuse': NONOBT, 'starts': starts, 'best': vals[0], 'q': vals[:5]}
if HANDLE:
    Z = best[1].reshape(NV, D); out['h'] = float(Z[:, -1].mean())
print(json.dumps(out))
