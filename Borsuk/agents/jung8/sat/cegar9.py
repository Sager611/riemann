#!/usr/bin/env python3
"""jung8 CEGAR: is there X ⊂ pool, V ⊂ X (indices 0..7, colours 0..7 fixed), no far pair in X, whose unit graph is
not 9-colourable (colour 8 = free colour)?  Master: SAT over x_i (i alive non-V) with far-pair clauses and, for each
full-pool colouring c found so far, a clause 'X contains a c-monochromatic unit pair'.  Slave: colour X (SAT); if
colourable, extend to the alive pool by min-conflicts search keeping X proper; add its clause.
Output: UNSAT (every compatible X ⊇ V is 9-colourable, certified by the finite colouring set) or CANDIDATE X.
Usage: cegar9.py pool.json alive.json maxiter seed"""
import json, sys, random, time
from pysat.solvers import Solver
D = json.load(open(sys.argv[1])); alive = json.load(open(sys.argv[2]))['alive']
maxit, seed = int(sys.argv[3]), int(sys.argv[4]); rng = random.Random(seed)
K = 9; V = list(range(8))
A = sorted(set(alive) | set(V)); pos = {v: i for i, v in enumerate(A)}; m = len(A)
unit = [(pos[i], pos[j]) for i, j in D['unit'] if i in pos and j in pos]
far = [(pos[i], pos[j]) for i, j in D['far'] if i in pos and j in pos]
adj = [[] for _ in range(m)]
for i, j in unit: adj[i].append(j); adj[j].append(i)
nonV = [i for i in range(m) if i >= 8]
# master
nv = m          # var i+1 <-> x_i
master = Solver(name='cd19')
for i in range(8): master.add_clause([i + 1])
for i, j in far: master.add_clause([-(i + 1), -(j + 1)])
aux = {}
def yvar(i, j):
    global nv
    key = (min(i, j), max(i, j))
    if key not in aux:
        nv += 1; aux[key] = nv
        master.add_clause([-nv, i + 1]); master.add_clause([-nv, j + 1])
    return aux[key]
def colour_X(X):
    """SAT colouring of unit graph on X with V fixed; returns dict or None"""
    Xs = sorted(X); idx = {v: t for t, v in enumerate(Xs)}
    s = Solver(name='cd19')
    var = lambda v, c: idx[v] * K + c + 1
    for v in Xs:
        s.add_clause([var(v, c) for c in range(K)])
        for c in range(K):
            for d in range(c + 1, K): s.add_clause([-var(v, c), -var(v, d)])
    for v in V: s.add_clause([var(v, v)])
    for i, j in unit:
        if i in idx and j in idx:
            for c in range(K): s.add_clause([-var(i, c), -var(j, c)])
    if not s.solve(): return None
    mdl = set(l for l in s.get_model() if l > 0)
    return {v: next(c for c in range(K) if var(v, c) in mdl) for v in Xs}
def extend(col, X, iters=4000):
    """full colouring of all alive points, proper on X, few conflicts elsewhere (min-conflicts on non-X)"""
    c = [0] * m
    for v in range(m):
        if v in col: c[v] = col[v]
    free = [v for v in nonV if v not in X]
    for v in free:   # greedy
        cnt = [0] * K
        for w in adj[v]: cnt[c[w]] += 1
        best = min(cnt); c[v] = rng.choice([k for k in range(K) if cnt[k] == best])
    def conflicts(v): return [w for w in adj[v] if c[w] == c[v]]
    for _ in range(iters):
        bad = [v for v in free if conflicts(v)]
        if not bad: break
        v = rng.choice(bad); cnt = [0] * K
        for w in adj[v]: cnt[c[w]] += 1
        best = min(cnt); c[v] = rng.choice([k for k in range(K) if cnt[k] == best])
    return c
t0 = time.time(); it = 0; res = None
while it < maxit:
    it += 1
    if not master.solve(): res = ('UNSAT', it); break
    mdl = master.get_model(); X = set(i for i in range(m) if mdl[i] > 0)
    col = colour_X(X)
    if col is None: res = ('CANDIDATE', sorted(A[i] for i in X)); break
    c = extend(col, X)
    confl = [(i, j) for i, j in unit if c[i] == c[j]]
    assert all(not (i in X and j in X) for i, j in confl)
    cl = []
    for i, j in confl:
        if i < 8 and j < 8: continue
        if i < 8: cl.append(j + 1)
        elif j < 8: cl.append(i + 1)
        else: cl.append(yvar(i, j))
    master.add_clause(cl)
    if it % 50 == 0: print(json.dumps({'it': it, '|X|': len(X), 'conflicts': len(confl), 'sec': round(time.time() - t0, 1)}), flush=True)
if res is None: res = ('TIMEOUT', it)
print(json.dumps({'result': res[0], 'iters': it, 'alive': m, 'sec': round(time.time() - t0, 1),
                  'X': res[1] if res[0] == 'CANDIDATE' else None}))
