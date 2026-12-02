#!/usr/bin/env python3
"""SAT model (stronger) of N-point sets in R^4 with alpha <= 3 containing a K4, using Lemma Lambda' (co-matching links):
for a co-matching set K (non-adjacent pairs inside K pairwise disjoint) the common neighbourhood L lies on S^(4-|K|) of
radius > 1/sqrt2:  |K| = 4: |L| <= 1;  |K| = 3: H[L] has <= 1 edge;  |K| = 2: H[L] pseudoforest (encoded: no 4 vertices
with >= 5 edges);  |K| = 1: no two vertex-disjoint triangles in H[L] (Kupavskii: odd cycles meet).  Plus alpha <= 3,
K5-free (5 mutually diametral points split anyway: R070), {0,1,2,3} a K4, deg >= N - 11 (Theorem A).
Models are written to OUT (screen them with comatch_screen.py / link_screen.py; each model is blocked as a labelled graph).
Usage: k4_sat2.py N MAXITER OUT.jsonl"""
import sys, json, itertools, time, importlib.util, os
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
t0 = time.time()
N, MAXITER, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
pool = IDPool(); cl = []
e = lambda a, b: pool.id(('e', min(a, b), max(a, b)))
V = range(N)
for Q in itertools.combinations(V, 4): cl.append([e(a, b) for a, b in itertools.combinations(Q, 2)])
for Q in itertools.combinations(V, 5): cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)])
for a, b in itertools.combinations(range(4), 2): cl.append([e(a, b)])
for v in V: cl.extend(CardEnc.atleast(lits=[e(v, u) for u in V if u != v], bound=N - 11, vpool=pool, encoding=EncType.seqcounter).clauses)
# m(Q, x): x adjacent to all of Q (only the direction needed: edges -> m)
def mvar(Q, x):
    key = ('m', Q, x)
    if key not in pool.obj2id:
        cl.append([-e(x, q) for q in Q] + [pool.id(key)])
    return pool.id(key)
# |K| = 4 co-matching (contains a C4 pattern): |L| <= 1
for Q in itertools.combinations(V, 4):
    a, b, c, d = Q
    for (p1, p2) in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
        # C4 avoiding the matching {p1, p2}: edges = all pairs except p1, p2
        pat = [pr for pr in itertools.combinations(Q, 2) if set(pr) != set(p1) and set(pr) != set(p2)]
        outs = [x for x in V if x not in Q]
        for u, w in itertools.combinations(outs, 2):
            cl.append([-e(*pr) for pr in pat] + [-e(u, q) for q in Q] + [-e(w, q) for q in Q])
# |K| = 3 co-matching (contains a P3): H[L] has <= 1 edge
for Q in itertools.combinations(V, 3):
    outs = [x for x in V if x not in Q]
    co = pool.id(('co3', Q))
    a, b, c = Q
    for pat in (((a, b), (b, c)), ((a, b), (a, c)), ((a, c), (b, c))):
        cl.append([-e(*pr) for pr in pat] + [co])
    fl = []
    for x, y in itertools.combinations(outs, 2):
        f = pool.id(('f3', Q, x, y)); cl.append([-mvar(Q, x), -mvar(Q, y), -e(x, y), f]); fl.append(f)
    for c_ in CardEnc.atmost(lits=fl, bound=1, vpool=pool, encoding=EncType.seqcounter).clauses: cl.append(c_ + [-co])
# |K| = 2 (any pair): H[L] has no 4 vertices with >= 5 edges
for P in itertools.combinations(V, 2):
    outs = [x for x in V if x not in P]
    for S in itertools.combinations(outs, 4):
        ms = [-mvar(P, x) for x in S]
        prs = list(itertools.combinations(S, 2))
        for drop in range(6):
            cl.append(ms + [-e(*pr) for i, pr in enumerate(prs) if i != drop])
# |K| = 1: no two vertex-disjoint triangles in N(v)  <=> no two K4s meeting in exactly one vertex
k = {}
for Q in itertools.combinations(V, 4):
    k[Q] = pool.id(('k', Q)); cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)] + [k[Q]])
for v in V:
    others = [u for u in V if u != v]
    for T1 in itertools.combinations(others, 3):
        for T2 in itertools.combinations([u for u in others if u not in T1], 3):
            if T2 < T1: continue
            cl.append([-k[tuple(sorted((v,) + T1))], -k[tuple(sorted((v,) + T2))]])
print(json.dumps({'vars': pool.top, 'clauses': len(cl), 'sec': round(time.time() - t0, 1)}), flush=True)
out = open(OUT, 'w'); it = 0
with Solver(name='cadical153', bootstrap_with=cl) as s:
    while it < MAXITER:
        ok = s.solve()
        if not ok: print(json.dumps({'status': 'UNSAT', 'iter': it, 'sec': round(time.time() - t0, 1)}), flush=True); break
        mdl = set(l for l in s.get_model() if l > 0)
        E = [(a, b) for a, b in itertools.combinations(V, 2) if e(a, b) in mdl]
        out.write(json.dumps({'nv': N, 'edges': E}) + '\n'); out.flush(); it += 1
        s.add_clause([-e(a, b) if (a, b) in set(E) else e(a, b) for a, b in itertools.combinations(V, 2)])
        print(json.dumps({'iter': it, 'edges': len(E), 'sec': round(time.time() - t0, 1)}), flush=True)
    else:
        print(json.dumps({'status': 'MAXITER', 'iter': it, 'sec': round(time.time() - t0, 1)}), flush=True)
