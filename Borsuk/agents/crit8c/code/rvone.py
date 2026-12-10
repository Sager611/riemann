#!/usr/bin/env python3
"""RV_d numerics for one graph given as group+S (Cayley) or edge list; optional vertex deletion.
Usage: rvone.py SPEC d STARTS SEED   SPEC = cay:GROUPFILE.json:s1,s2,...[:del=v1,v2] | json:EDGEFILE (nv, edges)
Prints best penalty, quantiles, max edge ip; saves best vectors to [local path]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, numpy as np
from scipy.optimize import minimize
spec, d, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def load(spec):
    t = spec.split(':')
    if t[0] == 'cay':
        G = json.load(open(t[1])); mul = G['mul']; n = len(mul); S = [int(x) for x in t[2].split(',')]
        A = np.zeros((n, n), bool)
        for u in range(n):
            for s in S: A[u, mul[u][s]] = True
        dele = []
        for x in t[3:]:
            if x.startswith('del='): dele = [int(y) for y in x[4:].split(',') if y]
        keep = [v for v in range(n) if v not in dele]
        return A[np.ix_(keep, keep)]
    rec = json.loads(open(t[1]).readline()); n = rec['nv']; A = np.zeros((n, n), bool)
    for a, b in rec['edges']: A[a, b] = A[b, a] = True
    return A
A = load(spec); n = A.shape[0]; t = 1.0 / d; E = np.argwhere(np.triu(A, 1))
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(n, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    ip = np.einsum('ij,ij->i', U[E[:, 0]], U[E[:, 1]]); r = np.maximum(ip + t, 0.0)
    val = np.sum(r * r); gU = np.zeros_like(U); w = 2 * r
    np.add.at(gU, E[:, 0], w[:, None] * U[E[:, 1]]); np.add.at(gU, E[:, 1], w[:, None] * U[E[:, 0]])
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
vals = []; best = (np.inf, None)
for s in range(starts):
    r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
vals = np.sort(vals); Z = best[1].reshape(n, d); U = Z / np.linalg.norm(Z, axis=1)[:, None]
np.save((_paths_os.path.join(_paths_tmp(), 'rv_best.npy')), U)
print(json.dumps({'n': n, 'edges': int(len(E)), 'd': d, 'starts': starts, 'best': float(vals[0]), 'q': [float(v) for v in vals[:5]], 'max_edge_ip': float(np.max(np.einsum('ij,ij->i', U[E[:, 0]], U[E[:, 1]])))}))
