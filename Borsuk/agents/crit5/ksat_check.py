#!/usr/bin/env python3
"""crit5: independent exact check of a kempe_sat.py model: proper colouring of G_T(Y) - v, five colours on N(v), every colour
pair locked (search inside the (a,b)-subgraph from the a-neighbours of v reaches a b-neighbour of v).
Usage: ksat_check.py set.json T model.json [--sub subset.json]"""
import json, sys
from fractions import Fraction as F
D = json.load(open(sys.argv[1])); Ts = sys.argv[2]; M = json.load(open(sys.argv[3]))
sub = json.load(open(sys.argv[sys.argv.index("--sub") + 1]))["indices"] if "--sub" in sys.argv else None
if "edges" in D:
    S = sub if sub is not None else list(range(D["n"]))
    Ss = set(S); N = {x: set() for x in S}
    for i, j in D["edges"]:
        if i in Ss and j in Ss:
            N[i].add(j); N[j].add(i)
else:
    P = [[F(t) for t in p] for p in D["points"]]
    S = sub if sub is not None else list(range(len(P)))
    T2 = F(Ts) ** 2
    N = {x: {y for y in S if y != x and sum((P[x][k] - P[y][k]) ** 2 for k in range(4)) > T2} for x in S}
v = M["v"]; c = {int(k): x for k, x in M["colour"].items()}
ok = set(c) == set(S) - {v} and all(isinstance(x, int) and 0 <= x < 5 for x in c.values())
ok = ok and all(c[x] != c[y] for x in c for y in N[x] if y != v)
ok = ok and {c[y] for y in N[v]} == set(range(5))
locks = 0
for a in range(5):
    for b in range(a + 1, 5):
        start = [y for y in N[v] if c.get(y) == a]
        seen = set(start); stack = list(start)
        while stack:
            x = stack.pop()
            for y in N[x]:
                if y != v and y not in seen and c.get(y) in (a, b):
                    seen.add(y); stack.append(y)
        locks += any(c.get(y) == b for y in seen & N[v])
print("model valid:", ok, " locked pairs:", locks, "/ 10", " ->", "LOCKED" if ok and locks == 10 else "NOT A LOCK CERTIFICATE")
sys.exit(0 if ok and locks == 10 else 1)
