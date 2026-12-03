#!/usr/bin/env python3
"""Independent exact verifier for an RV_d certificate: integer vectors w_u (one per vertex, no zero vector, dimension d);
for every edge uv: <w_u,w_v> < 0 and d^2 <w_u,w_v>^2 >= |w_u|^2 |w_v|^2  (=> cos(w_u,w_v) <= -1/d).
Checks dimension, vertex count, edge list against the graph file.  Usage: rv_verify.py CERT.json GRAPH.jsonl"""
import sys, json
from fractions import Fraction
c = json.load(open(sys.argv[1])); g = json.loads(open(sys.argv[2]).readline())
d = c['d']; W = c['vectors']; N = g['nv']; E = [tuple(sorted(e)) for e in g['edges']]
if len(W) != N: raise SystemExit('vertex count mismatch')
if sorted(tuple(sorted(e)) for e in c['edges']) != sorted(E): raise SystemExit('edge list mismatch')
for w in W:
    if len(w) != d or not all(isinstance(x, int) for x in w): raise SystemExit('bad vector')
    if all(x == 0 for x in w): raise SystemExit('zero vector')
dot = lambda x, y: sum(a * b for a, b in zip(x, y))
worst = Fraction(-1)
for a, b in E:
    ip = dot(W[a], W[b]); na = dot(W[a], W[a]); nb = dot(W[b], W[b])
    if not (ip < 0 and d * d * ip * ip >= na * nb): raise SystemExit('FAIL at edge %s' % ((a, b),))
    q = Fraction(ip * ip, na * nb)          # cos^2
    if -q > worst: worst = -q                # track max of -cos^2 (closest to -1/d^2)
print(json.dumps({'VERDICT': 'RV_%d holds (exact)' % d, 'N': N, 'edges': len(E), 'max_edge_cos_sq_neg': str(worst), 'bound': '-1/%d' % (d * d)}))
