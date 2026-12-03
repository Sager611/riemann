#!/usr/bin/env python3
"""Combinatorial test for the Moric-Pach (KP) route to K4-blow-ups with coincidences:
blocks P_0..P_{n-1} (4-subsets of a ground set of size V), cyclically consecutive blocks disjoint, and for all i, j:
|(P_i u P_{i+1}) n (P_j u P_{j+1})| >= 6 (KP in R^8). Question: can all V points be used (union = V)?
Usage: kp_comb.py n V [OUT.cnf]   (with OUT.cnf: only write the CNF, for kissat + drat-trim)"""
import sys, itertools
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool, CNF
from pysat.solvers import Cadical153
n, V = int(sys.argv[1]), int(sys.argv[2])
pool = IDPool(); x = lambda j, p: pool.id(('x', j, p))
cnf = CNF()
for j in range(n):
    cnf.extend(CardEnc.equals([x(j, p) for p in range(V)], 4, vpool=pool, encoding=EncType.seqcounter).clauses)
    for p in range(V): cnf.append([-x(j, p), -x((j + 1) % n, p)])
# s(i,p) = p in Sigma_i = P_i or P_{i+1}
s = lambda i, p: pool.id(('s', i, p))
for i in range(n):
    for p in range(V):
        a, b = x(i, p), x((i + 1) % n, p)
        cnf.extend([[-s(i, p), a, b], [s(i, p), -a], [s(i, p), -b]])
for i, j in itertools.combinations(range(n), 2):
    t = [pool.id(('t', i, j, p)) for p in range(V)]
    for p in range(V):
        cnf.extend([[-t[p], s(i, p)], [-t[p], s(j, p)]])
    cnf.extend(CardEnc.atleast(t, 6, vpool=pool, encoding=EncType.seqcounter).clauses)
for p in range(V): cnf.append([x(j, p) for j in range(n)])            # every point used
for j in range(4): cnf.append([x(0, j)])                               # symmetry: P_0 = {0,1,2,3}
if len(sys.argv) > 3: cnf.to_file(sys.argv[3]); print({'cnf': sys.argv[3], 'vars': pool.top, 'clauses': len(cnf.clauses)}); sys.exit(0)
sol = Cadical153(bootstrap_with=cnf.clauses)
ok = sol.solve()
print({'n': n, 'V': V, 'SAT': ok})
if ok:
    m = set(l for l in sol.get_model() if l > 0)
    print([sorted(p for p in range(V) if x(j, p) in m) for j in range(n)])
