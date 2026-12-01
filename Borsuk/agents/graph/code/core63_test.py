#!/usr/bin/env python3
"""Graph-first test of a known 6-chromatic graph with geometric origin: the 63-vector H4:01 orthogonality core (R043,
certs/d1_orth/h4_01_core63.txt; chi >= 6 by DRAT).  Is the graph (or a 6-critical subgraph) a diameter subgraph in R^4
(edges at distance 1, all pairs <= 1)?  A realisation would be a Borsuk counterexample in R^4.  R043 showed only local
rigidity of the spherical (non-Borsuk) realisation; this is a global random-start test.
Also: weighted Hoffman lower bound for chi_v (Lemma V: chi_v <= 5 is necessary in R^4) by projected ascent over B >= 0 on E.
Usage: core63_test.py STARTS TRIALS SEED"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
NS, TR, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed); t0 = time.time()
phi = (1 + 5 ** 0.5) / 2; V = []
for line in open('Borsuk/certs/d1_orth/h4_01_core63.txt'):
    if line.startswith('#'): continue
    t = list(map(int, line.split())); V.append([t[2 * i] + t[2 * i + 1] * phi for i in range(4)])
V = np.array(V); n = len(V); G = V @ V.T
E0 = [(i, j) for i in range(n) for j in range(i + 1, n) if abs(G[i, j]) < 1e-9]
def colourable(nv, E, c):
    s = Cadical153(); var = lambda v, q: v * c + q + 1
    for v in range(nv): s.add_clause([var(v, q) for q in range(c)])
    for (a, b) in E:
        for q in range(c): s.add_clause([-var(a, q), -var(b, q)])
    r = s.solve(); s.delete(); return r
assert not colourable(n, E0, 5)
def hoffman(E, nv, iters=3000):
    E = np.array(E); w = np.ones(len(E)); best = 0
    for it in range(iters):
        B = np.zeros((nv, nv)); B[E[:, 0], E[:, 1]] = w; B[E[:, 1], E[:, 0]] = w
        ev, U = np.linalg.eigh(B); lmax, lmin = ev[-1], ev[0]; x, y = U[:, -1], U[:, 0]
        ratio = 1 + lmax / -lmin; best = max(best, ratio)
        # gradient of log(lmax) - log(-lmin) wrt w_e: d lmax = 2 x_i x_j, d lmin = 2 y_i y_j
        g = 2 * x[E[:, 0]] * x[E[:, 1]] / lmax - 2 * y[E[:, 0]] * y[E[:, 1]] / lmin
        w = np.maximum(w * np.exp(0.05 * g / (np.abs(g).max() + 1e-12)), 1e-9)
    return best
def realise(nv, E, d):
    Es = set(E); P = np.array([(i, j) for i in range(nv) for j in range(i + 1, nv)]); isE = np.array([(i, j) in Es for i, j in P])
    def f(z):
        X = z.reshape(nv, d); D = X[P[:, 0]] - X[P[:, 1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum()
        Gd = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, P[:, 0], Gd); np.add.at(g, P[:, 1], -Gd)
        return val, g.ravel()
    best = np.inf
    for st in range(NS):
        z0 = rng.normal(size=nv * d) * rng.uniform(0.2, 0.5)
        r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
        best = min(best, r.fun)
        if best < 1e-13: break
    return best
print(json.dumps({'graph': 'core63', 'n': n, 'edges': len(E0), 'hoffman_lb_chi_v': round(hoffman(E0, n), 4), 'pen_R4': realise(n, E0, 4), 'sec': round(time.time() - t0)}), flush=True)
for tr in range(TR):
    order = rng.permutation(len(E0)); keep = [True] * len(E0)
    for idx in order:
        keep[idx] = False
        if colourable(n, [e for e, k in zip(E0, keep) if k], 5): keep[idx] = True
    Es = [e for e, k in zip(E0, keep) if k]; used = sorted({v for e in Es for v in e}); mp = {v: i for i, v in enumerate(used)}
    Es = [(mp[a], mp[b]) for a, b in Es]
    print(json.dumps({'trial': tr, 'nv': len(used), 'ne': len(Es), 'hoffman_lb_chi_v': round(hoffman(Es, len(used)), 4), 'pen_R4': realise(len(used), Es, 4), 'sec': round(time.time() - t0)}), flush=True)
