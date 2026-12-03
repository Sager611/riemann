#!/usr/bin/env python3
"""Exact RV_d certificate (Lemma RV screen, agent crit8): integer vectors w_u in Z^d with, for every edge uv,
<w_u,w_v> < 0 and d^2 <w_u,w_v>^2 >= |w_u|^2 |w_v|^2, i.e. <a_u,a_v> <= -1/d for a = w/|w| (exact integer arithmetic).
Search: numerical unit vectors with threshold T > 1/d (margin), then scaling by SCALE and rounding.
Usage: rv_cert.py GRAPH.jsonl d T STARTS SEED SCALE OUT.json"""
import sys, json, numpy as np
from scipy.optimize import minimize
fn, d, T, starts, seed, SCALE, OUT = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rec = json.loads(open(fn).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
Ea = np.array(E)
A = np.zeros((N, N), bool); A[Ea[:, 0], Ea[:, 1]] = True; A |= A.T
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(N, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]; G = U @ U.T
    R = np.where(A, np.maximum(G + T, 0.0), 0.0)
    gU = 2 * (R @ U); gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return 0.5 * np.sum(R * R), gZ.ravel()
def exact_ok(W):
    worst = None
    for a, b in E:
        ip = int(np.dot(W[a], W[b])); na = int(np.dot(W[a], W[a])); nb = int(np.dot(W[b], W[b]))
        if not (ip < 0 and d * d * ip * ip >= na * nb): return False, (a, b)
    return True, None
for s in range(starts):
    r = minimize(f, rng.normal(size=N * d), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
    if r.fun > 1e-20: continue
    Z = r.x.reshape(N, d); U = Z / np.linalg.norm(Z, axis=1)[:, None]
    W = np.rint(U * SCALE).astype(object)
    W = np.array([[int(x) for x in row] for row in W], dtype=object)
    ok, bad = exact_ok(W)
    if ok:
        G = U @ U.T
        json.dump({'graph': rec.get('name'), 'd': d, 'threshold': '-1/%d' % d, 'T_numeric': T, 'scale': SCALE,
                   'vectors': [[int(x) for x in row] for row in W], 'edges': [list(e) for e in E],
                   'max_edge_cos_numeric': float(G[A].max())}, open(OUT, 'w'))
        print(json.dumps({'ok': True, 'start': s, 'max_edge_cos': float(G[A].max()), 'out': OUT})); break
    print(json.dumps({'ok': False, 'start': s, 'bad': bad}))
