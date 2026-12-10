#!/usr/bin/env python3
"""Graph-first test (D7/D11/Q6): can graph H be realised in R^d with every H-edge at distance exactly 1 and every other pair at
distance <= 1?  (Then H is a subgraph of a diameter graph; chi(H) >= d + 2 would give a Borsuk counterexample.)
Minimises P(X) = sum_E (|x_u-x_v|^2 - 1)^2 + sum_nonE max(0, |x_u-x_v|^2 - 1)^2 by L-BFGS from random starts.
Usage: gf_realize.py GRAPH d STARTS SEED   GRAPH: SG:m:k | KG:m:k | MYC:K5 | HAJ:6"""
import os as _paths_os
import sys, itertools, json, numpy as np
from scipy.optimize import minimize
spec, d, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
def kneser(m, k, stable):
    V = [S for S in itertools.combinations(range(m), k) if not stable or all((b - a) % m not in (1, m - 1) for a, b in itertools.combinations(S, 2))]
    E = [(i, j) for i in range(len(V)) for j in range(i + 1, len(V)) if not set(V[i]) & set(V[j])]
    return len(V), E
def mycielski(n0, E0):
    E = list(E0) + [(u, n0 + v) for (u, v) in E0] + [(v, n0 + u) for (u, v) in E0] + [(n0 + u, 2 * n0) for u in range(n0)]
    return 2 * n0 + 1, E
def complete(n): return n, [(i, j) for i in range(n) for j in range(i + 1, n)]
t = spec.split(':')
if t[0] in ('SG', 'KG'): N, E = kneser(int(t[1]), int(t[2]), t[0] == 'SG')
elif t[0] == 'MYC': N, E = mycielski(*complete(int(t[1][1:])))
elif t[0] == 'HAJ':
    k = int(t[1]); n1, E1 = complete(k); E2 = [(a + k - 1, b + k - 1) for a, b in complete(k)[1]]   # second K_k shares vertex k-1
    E = [e for e in E1 if e != (0, k - 1)] + [e for e in E2 if e != (k - 1, k)] + [(0, k)]; N = 2 * k - 1
Es = set(E); NE = [(i, j) for i in range(N) for j in range(i + 1, N) if (i, j) not in Es]
Ei = np.array(E); Ni = np.array(NE) if NE else np.zeros((0, 2), int)
def f(z):
    X = z.reshape(N, d); g = np.zeros_like(X); val = 0.0
    D = X[Ei[:, 0]] - X[Ei[:, 1]]; s = (D * D).sum(1) - 1; val += (s * s).sum()
    G = (4 * s)[:, None] * D; np.add.at(g, Ei[:, 0], G); np.add.at(g, Ei[:, 1], -G)
    if len(Ni):
        D2 = X[Ni[:, 0]] - X[Ni[:, 1]]; s2 = np.maximum((D2 * D2).sum(1) - 1, 0); val += (s2 * s2).sum()
        G2 = (4 * s2)[:, None] * D2; np.add.at(g, Ni[:, 0], G2); np.add.at(g, Ni[:, 1], -G2)
    return val, g.ravel()
best = (np.inf, None)
for s_ in range(NS):
    z0 = rng.normal(size=N * d) * rng.uniform(0.2, 0.6)
    res = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
    if res.fun < best[0]: best = (res.fun, res.x)
X = best[1].reshape(N, d); Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
ed = np.array([Dm[i, j] for i, j in E]); ne = np.array([Dm[i, j] for i, j in NE]) if NE else np.zeros(1)
print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'd': d, 'starts': NS, 'min_penalty': float(best[0]), 'edge_len_range': [round(float(ed.min()), 5), round(float(ed.max()), 5)], 'max_nonedge': round(float(ne.max()), 5)}))
np.save((_paths_os.environ.get('RIEMANN_PATH_34036968A4', 'input-34036968a4-%s-%d')) % (spec.replace(':', '_'), d), X)
