#!/usr/bin/env python3
"""crit5: independent exact check of a kpeel.py lock-everything certificate (SAT side; no solver involved).
For every v of the induced subset Y: the stored colouring of Y - v is proper in G_T(Y) (edges d > T, exact rationals), N(v) sees
all five colours, and for each of the ten colour pairs {a,b} a search inside the (a,b)-coloured subgraph of G_T(Y) - v from the
a-coloured neighbours of v reaches a b-coloured neighbour of v. Then no vertex of Y is reducible by R4 or R5 in G_T(Y).
Usage: klock_check.py set.json kpeel_out.json"""
import json, sys
from fractions import Fraction as F

def fail(msg):
    print("FAIL:", msg); sys.exit(2)

D = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2]))
P = [[F(t) for t in p] for p in D["points"]]
Y = C["indices"]; T2 = F(C["T"]) ** 2
if len(set(Y)) != len(Y) or not all(isinstance(i, int) and 0 <= i < len(P) for i in Y):
    fail("bad indices")
N = {x: {y for y in Y if y != x and sum((P[x][k] - P[y][k]) ** 2 for k in range(4)) > T2} for x in Y}
if any(sum((P[x][k] - P[y][k]) ** 2 for k in range(4)) == T2 for x in Y for y in Y if x < y):
    fail("pair at distance exactly T")
good = 0
for v in Y:
    M = C["models"].get(str(v))
    if M is None:
        fail("no model for %d" % v)
    c = {int(k): x for k, x in M.items()}
    if set(c) != set(Y) - {v} or not all(isinstance(x, int) and 0 <= x < 5 for x in c.values()):
        fail("model domain for %d" % v)
    if any(c[x] == c[y] for x in c for y in N[x] if y != v):
        fail("model not proper for %d" % v)
    if {c[y] for y in N[v]} != set(range(5)):
        fail("N(v) misses a colour for %d" % v)
    for a in range(5):
        for b in range(a + 1, 5):
            seen = {y for y in N[v] if c[y] == a}; stack = list(seen)
            while stack:
                x = stack.pop()
                for y in N[x]:
                    if y != v and y not in seen and c[y] in (a, b):
                        seen.add(y); stack.append(y)
            if not any(c[y] == b for y in seen & N[v]):
                fail("pair %d,%d unlocked at %d" % (a, b, v))
    good += 1
deg = sorted(len(N[x]) for x in Y)
print("T =", C["T"], " |Y| =", len(Y), " far edges =", sum(deg) // 2, " min/max degree =", deg[0], "/", deg[-1],
      " vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked):", good, "/", len(Y))
print("LOCK-EVERYTHING CERTIFICATE VALID")
