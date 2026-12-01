#!/usr/bin/env python3
"""Edge-critical subgraphs of Schrijver/Kneser graphs vs Lemma T (agent graph).
Lemma T (agent n8) kills every topologically tight graph in dimension chi - 2; SG(m,k) itself is tight.  A chi-critical
*subgraph* H of SG(m,k) (or KG(m,k)) keeps chi = m - 2k + 2 but may lose topological tightness, so Lemma T does not exclude
H from R^(chi-2).  Test: random greedy deletion (edges in random order, optionally vertices first) keeping chi >= t
(t = m - 2k + 2) via SAT (python-sat, (t-1)-colourability), then realisability of H in R^(t-2) by penalty minimisation
(edges at distance 1, all pairs <= 1).  Realisation with penalty ~ 0 in R^(t-2) would be a Borsuk counterexample (n = t - 2).
Usage: crit_sub.py SG|KG m k TRIALS STARTS SEED OUT.jsonl"""
import sys, itertools, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
fam, m, k, T, NS, seed, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(seed); t = m - 2 * k + 2; dim = t - 2
def stable(S): return all((b - a) % m not in (1, m - 1) for a, b in itertools.combinations(S, 2))
V = [S for S in itertools.combinations(range(m), k) if fam == 'KG' or stable(S)]
E0 = [(i, j) for i in range(len(V)) for j in range(i + 1, len(V)) if not set(V[i]) & set(V[j])]
def colourable(nv, E, c):
    s = Cadical153(); var = lambda v, q: v * c + q + 1
    for v in range(nv): s.add_clause([var(v, q) for q in range(c)])
    for (a, b) in E:
        for q in range(c): s.add_clause([-var(a, q), -var(b, q)])
    s.add_clause([var(0, 0)]) if nv else None          # symmetry: vertex 0 gets colour 0 (sound)
    r = s.solve(); s.delete(); return r
assert not colourable(len(V), E0, t - 1), 'chi < t ?'
def greedy(E, verts):
    E = list(E); order = rng.permutation(len(E))
    keep = [True] * len(E)
    for idx in order:
        keep[idx] = False
        Es = [e for e, kk in zip(E, keep) if kk]
        if colourable(len(V), Es, t - 1): keep[idx] = True       # deletion would drop chi: keep the edge
    Es = [e for e, kk in zip(E, keep) if kk]
    used = sorted({v for e in Es for v in e})
    mp = {v: i for i, v in enumerate(used)}
    return [(mp[a], mp[b]) for a, b in Es], [V[v] for v in used]
def realise(nv, E, d):
    Es = set(E); P = np.array([(i, j) for i in range(nv) for j in range(i + 1, nv)]); isE = np.array([(i, j) in Es for i, j in P])
    def f(z):
        X = z.reshape(nv, d); D = X[P[:, 0]] - X[P[:, 1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum()
        G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
        return val, g.ravel()
    best = np.inf
    for st in range(NS):
        z0 = rng.normal(size=nv * d) * rng.uniform(0.2, 0.5)
        r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
        best = min(best, r.fun)
        if best < 1e-13: break
    return best
out = open(OUT, 'a'); t0 = time.time()
base = realise(len(V), E0, dim)
print(json.dumps({'family': fam, 'm': m, 'k': k, 't': t, 'nv': len(V), 'ne': len(E0), 'pen_full_dim_t-2': base}), flush=True)
for tr in range(T):
    Es, Vs = greedy(E0, None)
    pen = realise(len(Vs), Es, dim)
    deg = np.bincount(np.array(Es).ravel(), minlength=len(Vs))
    rec = {'family': fam, 'm': m, 'k': k, 't': t, 'trial': tr, 'nv': len(Vs), 'ne': len(Es), 'mindeg': int(deg.min()), 'pen_dim': dim, 'min_penalty': pen, 'sec': round(time.time() - t0)}
    out.write(json.dumps(rec | {'edges': Es, 'verts': Vs}) + '\n'); out.flush(); print(json.dumps(rec), flush=True)
