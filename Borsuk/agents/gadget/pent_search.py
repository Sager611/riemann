#!/usr/bin/env python3
"""pent_search.py — rational Reuleaux pentagrams on the S^2 link of a unit K_m (scaled frame: squared unit = 2).
phi = v/q, v in Z^3, |v|^2 = q^2 (1 + 1/m), <v_k, v_{k+2}> = q^2/m (edges, squared distance 2), and
<v_k, v_{k+1}> > q^2/m (non-edges, squared distance < 2).  Prints the first few solutions (up to symmetry crudely).
Usage: pent_search.py m q [max_solutions]"""
import sys, itertools, json
m, q = int(sys.argv[1]), int(sys.argv[2]); MAXS = int(sys.argv[3]) if len(sys.argv) > 3 else 5
from fractions import Fraction
N = Fraction(q * q * (m + 1), m)
if N.denominator != 1:
    print(json.dumps({'m': m, 'q': q, 'error': 'q^2(1+1/m) not integral'})); sys.exit()
N = int(N); T = Fraction(q * q, m)
if T.denominator != 1:
    print(json.dumps({'m': m, 'q': q, 'error': 'q^2/m not integral'})); sys.exit()
T = int(T)
r = int(N ** 0.5) + 1
vecs = [(a, b, c) for a in range(-r, r + 1) for b in range(-r, r + 1) for c in range(-r, r + 1) if a * a + b * b + c * c == N]
dot = lambda x, y: x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
# neighbours at exactly T (edges) and "compatible" (>= T) relation
idx = {v: i for i, v in enumerate(vecs)}
E = {i: [j for j in range(len(vecs)) if dot(vecs[i], vecs[j]) == T] for i in range(len(vecs))}
sols = []
# pentagram order: cycle in the graph is v0 - v2 - v4 - v1 - v3 - v0 (edges k ~ k+2)
# search cycle a0 a1 a2 a3 a4 (graph-consecutive), map back: v0=a0, v2=a1, v4=a2, v1=a3, v3=a4
n = len(vecs)
for a0 in range(n):
    for a1 in E[a0]:
        if a1 <= a0: continue
        for a2 in E[a1]:
            if a2 == a0: continue
            if dot(vecs[a2], vecs[a0]) <= T: continue
            for a3 in E[a2]:
                if a3 in (a0, a1): continue
                if dot(vecs[a3], vecs[a0]) <= T or dot(vecs[a3], vecs[a1]) <= T: continue
                for a4 in E[a3]:
                    if a4 in (a0, a1, a2): continue
                    if dot(vecs[a4], vecs[a0]) != T: continue
                    if dot(vecs[a4], vecs[a1]) <= T or dot(vecs[a4], vecs[a2]) <= T: continue
                    sols.append([vecs[a0], vecs[a3], vecs[a1], vecs[a4], vecs[a2]])
                    if len(sols) >= MAXS: break
                if len(sols) >= MAXS: break
            if len(sols) >= MAXS: break
        if len(sols) >= MAXS: break
    if len(sols) >= MAXS: break
print(json.dumps({'m': m, 'q': q, 'N': N, 'T': T, 'vectors': len(vecs), 'solutions': sols}))
