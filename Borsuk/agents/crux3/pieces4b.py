#!/usr/bin/env python3
"""pieces4b.py (agent crux3): refined sign pieces on ONE side (z >= 0) of the four-contact crux body, outside the contact caps
B(q_i, RHO0): P_k (mu >= 0, mu_k largest), F_{i,j} (mu_i <= 0 only, mu_j largest of the others), E_{ij,k} (mu_i, mu_j <= 0, mu_k >= mu_l).
Computes the max distance between every pair of pieces (multistart SLSQP seeded from sample pairs) and the same-side conflict graph
(max distance > 1 + 1e-6); tests bipartiteness.  Usage: pieces4b.py INST.json NS OUT.json [RHO0]"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]); OUT = sys.argv[3]; RHO0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
P = np.array(inst['centers']); r = inst['r']; ZT = 0.5; rng = np.random.default_rng(0)
Minv = np.linalg.inv(np.vstack([P[:, :3].T, np.ones(4)]))
def mu(v): return Minv @ np.r_[v[:3], 1.0]
def body(v): return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), ZT - v[3], v[3], np.sum((P - v) ** 2, 1) - RHO0 ** 2]
pieces = {}
for k in range(4):
    pieces['P%d' % k] = (lambda v, k=k: np.r_[mu(v), [mu(v)[k] - mu(v)[j] for j in range(4) if j != k]])
for i in range(4):
    for j in range(4):
        if j == i: continue
        others = [l for l in range(4) if l not in (i, j)]
        pieces['F%d,%d' % (i, j)] = (lambda v, i=i, j=j, o=others: np.r_[-mu(v)[i], np.delete(mu(v), i), [mu(v)[j] - mu(v)[l] for l in o]])
for i, j in itertools.combinations(range(4), 2):
    k, l = [m for m in range(4) if m not in (i, j)]
    for a, b in ((k, l), (l, k)):
        pieces['E%d%d,%d' % (i, j, a)] = (lambda v, i=i, j=j, a=a, b=b: np.r_[-mu(v)[i], -mu(v)[j], mu(v)[a], mu(v)[b], mu(v)[a] - mu(v)[b]])
X = rng.normal(size=(80000, 4)) * 0.35; X[:, 3] = np.abs(X[:, 3])
X = X[[np.min(body(x)) >= 0 for x in X]]
d = rng.normal(size=(40000, 4)); d[:, 3] = np.abs(d[:, 3]); d /= np.linalg.norm(d, axis=1, keepdims=True); sc = np.full(len(d), np.sqrt(r))
for p in P:
    dp = d @ p; sc = np.minimum(sc, dp + np.sqrt(dp * dp + 1 - p @ p))
pos = d[:, 3] > 1e-12; sc[pos] = np.minimum(sc[pos], ZT / d[pos, 3])
B = d * sc[:, None] * (1 - 1e-9); B = B[[np.min(body(x)) >= 0 for x in B]]
X = np.vstack([X, B])
samples = {k: X[[np.min(f(x)) >= -1e-12 for x in X]] for k, f in pieces.items()}
names = [k for k in pieces if len(samples[k]) > 0]
print('pieces', len(names), {k: len(samples[k]) for k in names}, flush=True)
def maxdist(a, b):
    fa, fb = pieces[a], pieces[b]; A, Bm = samples[a], samples[b]
    if len(A) > 1500: A = A[rng.choice(len(A), 1500, replace=False)]
    if len(Bm) > 1500: Bm = Bm[rng.choice(len(Bm), 1500, replace=False)]
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[body(z[:4]), body(z[4:]), fa(z[:4]), fb(z[4:])]}]
    DD = np.sum(A ** 2, 1)[:, None] + np.sum(Bm ** 2, 1)[None] - 2 * A @ Bm.T
    best = float(np.sqrt(max(DD.max(), 0)))
    for t in np.argsort(DD.ravel())[::-1][:NS]:
        ia, ib = divmod(int(t), len(Bm)); z0 = np.r_[A[ia], Bm[ib]]
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, float(np.sqrt(-res.fun)))
    return best
table = {}
for a, b in itertools.combinations_with_replacement(names, 2):
    table[a + '|' + b] = maxdist(a, b)
conf = [(a, b) for a, b in itertools.combinations(names, 2) if table[a + '|' + b] > 1 + 1e-6]
diam = {k: round(table[k + '|' + k], 4) for k in names}
print('piece diameters (max)', max(diam.values()))
print('same-side conflicts', len(conf))
for a, b in sorted(conf, key=lambda e: -table[e[0] + '|' + e[1]]): print('  %s ~ %s  %.4f' % (a, b, table[a + '|' + b]))
# bipartiteness
adj = {k: set() for k in names}
for a, b in conf: adj[a].add(b); adj[b].add(a)
col = {}; bip = True
for s in names:
    if s in col: continue
    col[s] = 0; stack = [s]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in col: col[w] = 1 - col[u]; stack.append(w)
            elif col[w] == col[u]: bip = False
print('same-side conflict graph bipartite:', bip, ' 2-colouring:', col if bip else None)
json.dump({'names': names, 'table': table, 'bipartite': bip}, open(OUT, 'w'))
