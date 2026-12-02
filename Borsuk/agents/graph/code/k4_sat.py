#!/usr/bin/env python3
"""SAT model of 16-point sets in R^4 with alpha <= 3 that contain a K4 (counting route, after Corollary K4F).
Graph on V = {0..N-1}: alpha <= 3; K5-free; {0,1,2,3} a K4; no two K4s meeting in exactly one vertex (a vertex link on S^3
cannot contain two disjoint triangles: Kupavskii Thm 2 (odd cycles meet)); every pair has <= PL common neighbours (Lambda');
every vertex has >= N-11 neighbours (Theorem A on the non-neighbourhood: alpha <= 2 => <= 10 points).
Usage: k4_sat.py N PL MAXSOL OUT.jsonl   (MAXSOL solutions with symmetry breaking: rows 4..N-1 lex-sorted by adjacency to K)"""
import sys, json, itertools, time
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
t0 = time.time()
N, PL, MAXSOL, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
pool = IDPool()
e = lambda a, b: pool.id(('e', min(a, b), max(a, b)))
cnf = CNF()
V = range(N)
for Q in itertools.combinations(V, 4): cnf.append([e(a, b) for a, b in itertools.combinations(Q, 2)])            # alpha <= 3
for Q in itertools.combinations(V, 5): cnf.append([-e(a, b) for a, b in itertools.combinations(Q, 2)])           # K5-free
for a, b in itertools.combinations(range(4), 2): cnf.append([e(a, b)])                                           # K4 on 0..3
k = {}
for Q in itertools.combinations(V, 4):
    k[Q] = pool.id(('k', Q)); cnf.append([-e(a, b) for a, b in itertools.combinations(Q, 2)] + [k[Q]])
quads = list(k)
for v in V:
    others = [u for u in V if u != v]
    for T1 in itertools.combinations(others, 3):
        rest = [u for u in others if u not in T1 and u > min(T1)]
        for T2 in itertools.combinations(rest, 3):
            if min(T2) < min(T1): continue
            Q1 = tuple(sorted((v,) + T1)); Q2 = tuple(sorted((v,) + T2))
            cnf.append([-k[Q1], -k[Q2]])
for u, w in itertools.combinations(V, 2):
    cs = []
    for x in V:
        if x in (u, w): continue
        c = pool.id(('c', u, w, x)); cnf.append([-e(u, x), -e(w, x), c]); cs.append(c)
    enc = CardEnc.atmost(lits=cs, bound=PL, vpool=pool, encoding=EncType.seqcounter); cnf.extend(enc.clauses)
for v in V:
    enc = CardEnc.atleast(lits=[e(v, u) for u in V if u != v], bound=N - 11, vpool=pool, encoding=EncType.seqcounter); cnf.extend(enc.clauses)
print(json.dumps({'vars': pool.top, 'clauses': len(cnf.clauses), 'sec': round(time.time() - t0, 1)}), flush=True)
out = open(OUT, 'w'); nsol = 0
with Solver(name='cadical153', bootstrap_with=cnf.clauses) as s:
    while nsol < MAXSOL:
        ok = s.solve()
        if not ok: break
        mdl = set(l for l in s.get_model() if l > 0)
        E = [(a, b) for a, b in itertools.combinations(V, 2) if e(a, b) in mdl]
        out.write(json.dumps({'nv': N, 'edges': E}) + '\n'); out.flush(); nsol += 1
        s.add_clause([-e(a, b) if (a, b) in set(E) else e(a, b) for a, b in itertools.combinations(V, 2)])
        print(json.dumps({'sol': nsol, 'edges': len(E), 'sec': round(time.time() - t0, 1)}), flush=True)
print(json.dumps({'status': 'SAT' if nsol else 'UNSAT', 'solutions': nsol, 'sec': round(time.time() - t0, 1)}), flush=True)
