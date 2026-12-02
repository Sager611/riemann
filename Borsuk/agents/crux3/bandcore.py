#!/usr/bin/env python3
"""bandcore.py (agent crux3): small UNSAT core of a band (or far) obstruction for crux4 + its anatomy.
Selector-variable encoding, iterated CaDiCaL cores under assumptions, then deletion minimisation (time-capped).
Anatomy: |x|, x4, sign/refined piece of each core point, over-unit pairs (> 1) inside the core and the piece pairs they join.
Usage: bandcore.py POINTS.npy T band|far OUTPREFIX [DELETE_SEC]"""
import sys, json, time, itertools, numpy as np
from collections import Counter
from pysat.solvers import Cadical153, Glucose4
X = np.load(sys.argv[1])[:, :4]; T = float(sys.argv[2]); MODE = sys.argv[3]; OUT = sys.argv[4]; DSEC = float(sys.argv[5]) if len(sys.argv) > 5 else 900
n = len(X); nn = (X * X).sum(1); D2 = nn[:, None] + nn[None] - 2 * X @ X.T
E = [(a, b) for a in range(n) for b in range(a + 1, n) if D2[a, b] >= T * T and (MODE == 'far' or D2[a, b] <= 1.0)]
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
def unsat_core(V):
    V = sorted(V); idx = {v: k for k, v in enumerate(V)}; m = len(V)
    s = Cadical153(); col = lambda k, c: 5 * k + c + 1; sel = lambda k: 5 * m + k + 1
    for k in range(m): s.add_clause([-sel(k)] + [col(k, c) for c in range(5)])
    for a, b in E:
        if a in idx and b in idx:
            for c in range(5): s.add_clause([-col(idx[a], c), -col(idx[b], c)])
    ok = s.solve(assumptions=[sel(k) for k in range(m)])
    if ok: s.delete(); return None
    core = s.get_core(); s.delete()
    return [V[l - 5 * m - 1] for l in core]
t0 = time.time(); V = list(range(n)); hist = [n]
while True:
    C = unsat_core(V)
    assert C is not None, 'not UNSAT'
    if len(C) >= len(V): break
    V = C; hist.append(len(V))
print(json.dumps({'core_hist': hist, 'sec': round(time.time() - t0, 1)}), flush=True)
# deletion minimisation (Glucose4 with a conflict budget per check; undecided = keep the vertex)
def unsat_budget(V, budget=300000):
    V = sorted(V); idx = {v: k for k, v in enumerate(V)}; m = len(V)
    s = Glucose4(); col = lambda k, c: 5 * k + c + 1
    for k in range(m): s.add_clause([col(k, c) for c in range(5)])
    for a, b in E:
        if a in idx and b in idx:
            for c in range(5): s.add_clause([-col(idx[a], c), -col(idx[b], c)])
    s.conf_budget(budget); ok = s.solve_limited(); s.delete()
    return ok is False
order = sorted(V, key=lambda v: len(adj[v] & set(V)))
for v in order:
    if time.time() - t0 > DSEC: break
    W = [u for u in V if u != v]
    if unsat_budget(W): V = W
hist.append(len(V)); V = sorted(V); Y = X[V]
np.save(OUT + '_core.npy', Y)
# anatomy
qs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / 3.0
def mu(x): return (1 + 9 * qs @ x[:3]) / 4
def piece(x):
    m = mu(x); h = '+' if x[3] >= 0 else '-'
    if min(np.sum((np.c_[qs, np.zeros(4)] - x) ** 2, 1)) < 0.05 ** 2: return 'Z%d' % int(np.argmin(np.sum((np.c_[qs, np.zeros(4)] - x) ** 2, 1)))
    neg = [i for i in range(4) if m[i] < 0]
    if not neg: return 'P%d%s' % (int(np.argmax(m)), h)
    pos = [i for i in range(4) if m[i] >= 0]; j = max(pos, key=lambda i: m[i])
    if len(neg) == 1: return 'F%d,%d%s' % (neg[0], j, h)
    return 'E%d%d,%d%s' % (neg[0], neg[1], j, h)
P = [piece(x) for x in Y]; k = len(V)
DD = D2[np.ix_(V, V)]
over = [(a, b) for a in range(k) for b in range(a + 1, k) if DD[a, b] > 1.0]
band = [(a, b) for a in range(k) for b in range(a + 1, k) if T * T <= DD[a, b] <= 1.0]
deg = Counter(); [deg.update([a, b]) for a, b in band]
res = {'n_in': n, 'edges_in': len(E), 'core_hist': hist, 'core': k, 'core_band_edges': len(band), 'core_over_unit_pairs': len(over),
       'min_deg': min(deg[a] for a in range(k)), 'max_deg': max(deg.values()),
       'radius_quartiles': np.quantile(np.linalg.norm(Y, axis=1), [0, .25, .5, .75, 1]).round(4).tolist(),
       'x4_quartiles': np.quantile(Y[:, 3], [0, .25, .5, .75, 1]).round(4).tolist(),
       'pieces': Counter(P).most_common(),
       'over_unit_piece_pairs': Counter(tuple(sorted((P[a], P[b]))) for a, b in over).most_common(25),
       'max_over': float(np.sqrt(DD.max())), 'sec': round(time.time() - t0, 1)}
json.dump(res, open(OUT + '_core.json', 'w')); print(json.dumps(res), flush=True)
