#!/usr/bin/env python3
"""Subspace orthogonal representation with block dimensions dims[v] (spherical lift of an unequal blow-up).
Y_v of dim dims[v] in R^D, Y_v ⊥ Y_w on edges of the base graph.  penalty as in subrep.py.
Usage: subrep2.py BASE.jsonl DIMS(comma, per vertex; or 'k:3' all 3) D STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
fn, dims_s, D, starts, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rec = json.loads(open(fn).readline()); n = rec['nv']; E = np.array(rec['edges'])
A = np.zeros((n, n), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T
dims = [int(dims_s.split(':')[1])] * n if dims_s.startswith('k:') else [int(x) for x in dims_s.split(',')]
blk = np.repeat(np.arange(n), dims); NV = len(blk)
same = blk[:, None] == blk[None, :]
EA = A[blk[:, None], blk[None, :]]
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(NV, D); G = Z @ Z.T
    R = np.where(same, G - np.eye(NV), 0.0) + np.where(EA, G, 0.0)
    return 0.5 * np.sum(R * R), (2 * R @ Z).ravel()
vals = []
for s in range(starts):
    r = minimize(f, (rng.normal(size=(NV, D)) / np.sqrt(D)).ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-14})
    vals.append(r.fun)
vals.sort()
print(json.dumps({'graph': rec.get('name'), 'dims': dims, 'D': D, 'starts': starts, 'best': vals[0], 'q': vals[:4]}))
