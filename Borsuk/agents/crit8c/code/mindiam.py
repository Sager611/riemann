#!/usr/bin/env python3
"""Min-diameter over the unit-distance variety (agent crit8c): minimise t subject to |x_u - x_v|^2 = 1 on edges and
|x_u - x_v|^2 <= t on non-edges (coincidences allowed).  A realisation as a diameter subgraph exists iff min t <= 1.
Starts: unit-distance realisations (edges-only penalty from random points), then SLSQP on (X, t).
Usage: mindiam.py GRAPH.jsonl d STARTS SEED [anchorK7: comma list]   (anchor fixes those vertices on a unit regular simplex)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, time, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
Es = set(map(tuple, E.tolist())); NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es])
rng = np.random.default_rng(seed)
def fe(z):
    X = z.reshape(N, d); D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0
    G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
    return float(r @ r), g.ravel()
def sq(X, P):
    D = X[P[:, 0]] - X[P[:, 1]]; return np.einsum('ij,ij->i', D, D), D
def jac_sq(X, P):
    s, D = sq(X, P); J = np.zeros((len(P), N, d)); idx = np.arange(len(P))
    J[idx, P[:, 0]] = 2 * D; J[idx, P[:, 1]] = -2 * D
    return J.reshape(len(P), N * d)
res = []; t0 = time.time()
for st in range(starts):
    r = minimize(fe, rng.normal(size=N * d) * 0.4, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-24, 'gtol': 1e-15})
    if r.fun > 1e-16: continue
    X0 = r.x.reshape(N, d); X0 -= X0.mean(0)
    t_init = float(sq(X0, NE)[0].max())
    z0 = np.concatenate([X0.ravel(), [t_init]])
    cons = [{'type': 'eq', 'fun': lambda z: sq(z[:-1].reshape(N, d), E)[0] - 1.0,
             'jac': lambda z: np.hstack([jac_sq(z[:-1].reshape(N, d), E), np.zeros((len(E), 1))])},
            {'type': 'ineq', 'fun': lambda z: z[-1] - sq(z[:-1].reshape(N, d), NE)[0],
             'jac': lambda z: np.hstack([-jac_sq(z[:-1].reshape(N, d), NE), np.ones((len(NE), 1))])}]
    o = minimize(lambda z: z[-1], z0, jac=lambda z: np.concatenate([np.zeros(N * d), [1.0]]), method='SLSQP', constraints=cons,
                 options={'maxiter': 3000, 'ftol': 1e-12})
    X = o.x[:-1].reshape(N, d); se = sq(X, E)[0]; sn = sq(X, NE)[0]
    res.append((float(sn.max()), float(np.abs(se - 1).max()), t_init))
    print(json.dumps({'start': st, 'diam2_init': round(t_init, 4), 'diam2_min': float(sn.max()), 'edge_err': float(np.abs(se - 1).max()), 'ok': bool(o.success), 'sec': round(time.time() - t0, 1)}), flush=True)
    if sn.max() <= 1 + 1e-9 and np.abs(se - 1).max() < 1e-9:
        np.save((_paths_os.path.join(_paths_tmp(), 'mindiam_sol.npy')), X); print('REALISATION FOUND'); break
good = [x for x in res if x[1] < 1e-7]
print(json.dumps({'starts_feasible_ud': len(res), 'best_diam2': min(x[0] for x in good) if good else None}))
