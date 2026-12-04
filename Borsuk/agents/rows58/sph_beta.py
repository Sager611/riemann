#!/usr/bin/env python3
"""rows58: beta_K of finite subsets of the sphere S^d: largest angle theta such that the graph {pairs at angle >= theta} is not
K-colourable (bisection over the pair angles, SAT). For the contact star X_0 = {p_0} + Sigma_0 at the n-dim three-contact
endpoint (Sigma_0 = S^{n-2} of radius 1/2, all at distance 1 from p_0), beta_{n+1}(X_0 sample) = sin(theta*/2) with d = n - 2,
K = n.  Samples: random uniform + optional regular polytope vertices.  Usage: sph_beta.py d K N SEED [poly]"""
import sys, json, itertools, numpy as np
from pysat.solvers import Cadical153
d, K, N, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); poly = sys.argv[5] if len(sys.argv) > 5 else ''
rng = np.random.default_rng(seed)
U = rng.normal(size=(N, d + 1)); U /= np.linalg.norm(U, axis=1, keepdims=True)
if poly == '600cell' and d == 3:
    g = (1 + 5 ** 0.5) / 2; V = []
    for s in itertools.product([-1, 1], repeat=4): V.append(np.array(s) * 0.5)
    for i in range(4):
        for s in (-1, 1):
            e = np.zeros(4); e[i] = s; V.append(e)
    base = np.array([g, 1, 1 / g, 0]) / 2
    evp = [p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evp:
        for s in itertools.product([-1, 1], repeat=3):
            v = np.zeros(4); vals = base[[0, 1, 2]] * np.array(s)
            v[p[0]], v[p[1]], v[p[2]], v[p[3]] = vals[0], vals[1], vals[2], 0
            V.append(v)
    V = np.unique(np.round(np.array(V), 12), axis=0); U = np.vstack([V, U])
U = np.vstack([U, -U])                                                 # antipodally closed
n = len(U); G = np.clip(U @ U.T, -1, 1); iu = np.triu_indices(n, 1); ang = np.arccos(G[iu])
def col(theta):
    m = ang >= theta - 1e-12; E = list(zip(iu[0][m].tolist(), iu[1][m].tolist()))
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(K)])
    for i, j in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    if E: s.add_clause([v(E[0][0], 0)]); s.add_clause([v(E[0][1], 1)])
    ok = s.solve(); s.delete(); return ok
vals = np.unique(np.round(ang, 12)); vals = vals[vals >= np.radians(90)]
a, b = 0, len(vals) - 1; best = None
while a <= b:
    mid = (a + b) // 2
    if not col(vals[mid]): best = vals[mid]; a = mid + 1
    else: b = mid - 1
print(json.dumps({'d': d, 'K': K, 'points': n, 'poly': poly, 'theta_star_deg': None if best is None else round(float(np.degrees(best)), 4),
                  'chord_at_radius_half': None if best is None else round(float(np.sin(best / 2)), 6)}))
