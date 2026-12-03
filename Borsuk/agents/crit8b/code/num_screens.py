#!/usr/bin/env python3
"""Numerical screens (agent crit8b). Not proofs.
  vc   : rank-d vector colouring (Lemma RV): unit a_u in R^d, <a_u,a_v> <= -t on edges (t default 1/d).
         penalty = sum_edges max(<a_u,a_v> + t, 0)^2
  real : diameter-subgraph realisation in R^d: |x_u-x_v|^2 = 1 on edges, <= 1 on non-edges (coincidences allowed).
         penalty = sum_edges (s-1)^2 + sum_nonedges max(s-1,0)^2
Usage: num_screens.py MODE GRAPH.jsonl d STARTS SEED [t] [--save OUT.npy] [--maxtime SEC]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
mode, fn, d, starts, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
args = sys.argv[6:]
t = 1.0 / d
if args and not args[0].startswith('--'): t = float(args[0])
save = args[args.index('--save') + 1] if '--save' in args else None
maxtime = float(args[args.index('--maxtime') + 1]) if '--maxtime' in args else 1e9
rec = json.loads(open(fn).readline())
N = rec['nv']; E = np.array(rec['edges'])
A = np.zeros((N, N), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T
NE = ~A & ~np.eye(N, dtype=bool)
rng = np.random.default_rng(seed)
def f_vc(z):
    Z = z.reshape(N, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    G = U @ U.T
    R = np.where(A, np.maximum(G + t, 0.0), 0.0)
    val = 0.5 * np.sum(R * R)
    gU = 2 * (R @ U)
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
def f_real(z):
    X = z.reshape(N, d); G = X @ X.T; n2 = np.diag(G)
    S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    val = 0.5 * np.sum(R * R)
    # d/dX of 0.5*sum R^2 over ordered pairs: each unordered counted twice
    W = R
    g = 4 * (np.sum(W, 1)[:, None] * X - W @ X)
    return val, (g / 2).ravel() * 2
f = f_vc if mode == 'vc' else f_real
t0 = time.time(); vals = []; best = (np.inf, None)
for s in range(starts):
    if time.time() - t0 > maxtime: break
    Z0 = rng.normal(size=(N, d)) * (1.0 if mode == 'vc' else 0.4)
    r = minimize(f, Z0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-13})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
vals = np.sort(vals)
Z = best[1].reshape(N, d)
out = {'mode': mode, 'graph': rec.get('name', fn), 'N': N, 'd': d, 'starts': len(vals), 'best': float(vals[0]),
       'q': [float(v) for v in vals[:5]], 'sec': round(time.time() - t0, 1)}
if mode == 'vc':
    U = Z / np.linalg.norm(Z, axis=1)[:, None]; G = U @ U.T
    out['t'] = t; out['max_edge_ip'] = float(G[A].max())
else:
    G = Z @ Z.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    out['max_edge_dev'] = float(np.abs(S[A] - 1).max()); out['max_nonedge'] = float(S[NE].max())
    c = Z.mean(0); out['rad2_max'] = float(((Z - c) ** 2).sum(1).max())
if save: np.save(save, Z)
print(json.dumps(out))
