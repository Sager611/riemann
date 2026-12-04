#!/usr/bin/env python3
"""edm6: numerical realisation of a graph H as a diameter subgraph of R^d (unit edges, all pairs <= 1, coincidences allowed).
Penalty = sum_edges (s-1)^2 + sum_nonedges max(s-1,0)^2, s = squared distance (each unordered pair once). Not a proof.
Inits: 'rand' (gaussian, scale 1/sqrt(2d)) or 'seed:FILE.npy' (unit vectors a_u; x_u = rho a_u, rho^2 ~ U[0.38,0.43], + noise).
Usage: real6.py GRAPH.json d STARTS SEED INIT [--save OUT.npy] [--maxtime SEC]
GRAPH.json: {"n": n, "edges": [[u,v],...]}"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
fn, d, starts, seed, init = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
args = sys.argv[6:]
save = args[args.index('--save') + 1] if '--save' in args else None
maxtime = float(args[args.index('--maxtime') + 1]) if '--maxtime' in args else 1e18
H = json.load(open(fn)); n = H['n']; E = np.array(H['edges'], int)
A = np.zeros((n, n), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T
NE = ~A; np.fill_diagonal(NE, False)
rng = np.random.default_rng(seed)
Useed = np.load(init.split(':', 1)[1]) if init.startswith('seed:') else None
def f(z):
    # val = (1/2) sum_{u<v} R_uv^2 ; d val / d x_u = sum_v R_uv * 2 (x_u - x_v)
    X = z.reshape(n, d); G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    val = 0.25 * np.sum(R * R)
    g = 2.0 * (np.sum(R, 1)[:, None] * X - R @ X)
    return val, g.ravel()
def penalty(X):
    G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    return 0.5 * np.sum(R * R), S
t0 = time.time(); vals = []; best = (np.inf, None)
for st in range(starts):
    if time.time() - t0 > maxtime: break
    if Useed is not None:
        rho = np.sqrt(rng.uniform(0.38, 0.43)); X0 = rho * Useed + rng.normal(size=(n, d)) * rng.uniform(0.0, 0.05)
    else:
        X0 = rng.normal(size=(n, d)) / np.sqrt(2.0 * d)
    r = minimize(f, X0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-14})
    X = r.x.reshape(n, d); p, S = penalty(X)
    vals.append(p)
    if p < best[0]: best = (p, X)
X = best[1]; p, S = penalty(X)
off = ~np.eye(n, dtype=bool)
out = {'graph': fn, 'n': n, 'm': int(len(E)), 'd': d, 'init': init, 'starts': len(vals), 'best': float(p),
       'q': [float(v) for v in sorted(vals)[:5]], 'median': float(np.median(vals)) if vals else None,
       'edge_dev_max': float(np.abs(S[A] - 1).max()), 'nonedge_max': float(S[NE].max()) if NE.any() else 0.0,
       'coincident_pairs(s<1e-4)': int(np.sum(S[off] < 1e-4) // 2), 'sec': round(time.time() - t0, 1)}
if save: np.save(save, X)
print(json.dumps(out))
