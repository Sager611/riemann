#!/usr/bin/env python3
"""Greedy search for a small simplex-rigid induced core of H (agent crit8c).  A vertex set S is called numerically
simplex-rigid in R^d if every exact diameter-1 realisation of H[S] found from STARTS cold starts (penalty < 1e-20)
consists of coincidence classes whose distinct points are pairwise at distance 1 (a face of a unit regular simplex),
with at least MINREAL exact realisations found.  Greedy: try deleting vertices in random order, keep the deletion if the
smaller set stays rigid.  Usage: core_rigid.py GRAPH.jsonl d STARTS SEED [start_set: comma | all-minus:v]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N0 = rec['nv']; E0 = [tuple(e) for e in rec['edges']]
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
spec = sys.argv[5] if len(sys.argv) > 5 else 'all-minus:0'
if spec.startswith('all-minus:'): S = [v for v in range(N0) if v not in [int(x) for x in spec[10:].split(',')]]
else: S = [int(x) for x in spec.split(',')]
MINREAL = 8
rng = np.random.default_rng(seed)
def test(S):
    idx = {v: i for i, v in enumerate(S)}; N = len(S)
    E = np.array([(idx[a], idx[b]) for a, b in E0 if a in idx and b in idx]); Es = set(map(tuple, E.tolist()))
    NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es])
    def f(z):
        X = z.reshape(N, d); g = np.zeros_like(X)
        D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
        G = (4 * r)[:, None] * D; np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
        D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
        G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
        return float(val), g.ravel()
    nreal = 0; nonsimp = 0
    for st in range(starts):
        r = minimize(f, rng.normal(size=N * d) * 0.33, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-26, 'gtol': 1e-16})
        if r.fun > 1e-20: continue
        nreal += 1
        X = r.x.reshape(N, d); Sq = ((X[:, None] - X[None]) ** 2).sum(-1)
        off = Sq[np.triu_indices(N, 1)]
        if not np.all((off < 1e-7) | (np.abs(off - 1) < 1e-7)): nonsimp += 1
        if nonsimp: break
    return nreal, nonsimp
t0 = time.time(); nr, ns = test(S)
print(json.dumps({'size': len(S), 'nreal': nr, 'nonsimplex': ns, 'sec': round(time.time() - t0, 1)}), flush=True)
if ns or nr < MINREAL: raise SystemExit('start set not rigid')
order = list(S); rng.shuffle(order)
for v in order:
    T = [x for x in S if x != v]
    nr, ns = test(T)
    ok = (ns == 0 and nr >= MINREAL)
    print(json.dumps({'try_delete': v, 'size': len(T), 'nreal': nr, 'nonsimplex': ns, 'kept_deleted': ok, 'sec': round(time.time() - t0, 1)}), flush=True)
    if ok: S = T
print(json.dumps({'core': S, 'size': len(S)}))
