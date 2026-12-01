#!/usr/bin/env python3
"""Realisability in R^d of a graph H as a diameter subgraph (homomorphic images allowed) with squared circumradius <= RMAX:
penalty P = sum_E (d^2-1)^2 + sum_nonE max(0, d^2-1)^2 + sum_v max(0, |x_v - c|^2 - RMAX)^2 (c free), L-BFGS, starts.
P = 0 for chi(H) >= 6, d = 4 would be a counterexample.  Usage: gf3.py GRAPH d STARTS SEED RMAX"""
import sys, json, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/cex4')
from gfam import build
spec, d, NS, seed, RMAX = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
N, E = build(spec); E = sorted(set(tuple(sorted(e)) for e in E)); Es = set(E)
NE = [(i, j) for i in range(N) for j in range(i + 1, N) if (i, j) not in Es]
Ei = np.array(E); Ni = np.array(NE)
rng = np.random.default_rng(seed)
def f(z):
    X = z[:N * d].reshape(N, d); c = z[N * d:]; g = np.zeros_like(X); val = 0.0
    D = X[Ei[:, 0]] - X[Ei[:, 1]]; s = (D * D).sum(1) - 1; val += (s * s).sum()
    G = (4 * s)[:, None] * D; np.add.at(g, Ei[:, 0], G); np.add.at(g, Ei[:, 1], -G)
    D2 = X[Ni[:, 0]] - X[Ni[:, 1]]; s2 = np.maximum((D2 * D2).sum(1) - 1, 0); val += (s2 * s2).sum()
    G2 = (4 * s2)[:, None] * D2; np.add.at(g, Ni[:, 0], G2); np.add.at(g, Ni[:, 1], -G2)
    W = X - c; q = np.maximum((W * W).sum(1) - RMAX, 0); val += (q * q).sum()
    g += (4 * q)[:, None] * W; gc = -((4 * q)[:, None] * W).sum(0)
    return val, np.r_[g.ravel(), gc]
vals = []; best = (np.inf, None)
for s_ in range(NS):
    z0 = np.r_[rng.normal(size=N * d) * rng.uniform(0.2, 0.6), np.zeros(d)]
    res = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-17})
    vals.append(res.fun)
    if res.fun < best[0]: best = (res.fun, res.x)
vals = np.sort(vals)
print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'd': d, 'RMAX': RMAX, 'starts': NS, 'min_penalty': float(best[0]), 'median': float(vals[len(vals) // 2])}))
np.save('Borsuk/agents/cex4/out/gf3_%s_d%d_r%s.npy' % (''.join(ch if ch.isalnum() else '_' for ch in spec)[:40], d, RMAX), best[1])
