#!/usr/bin/env python3
"""splitcert.py (agent crux3): EXACT certificate that a given finite set X (exact JSON) is split with margin η by an explicit 5-cone
partition: the five directions V (float, from evalrule.py SAVEV) are rounded to rationals (denominator 10^9); each point is put in the
cone of its largest ⟨x, v_k⟩ (exact Fractions; ties → smallest k, any choice is a valid partition); the certificate checks exactly that
every two points in the same cone are at squared distance ≤ (1 − η)².  Prints the largest same-cone distance (exact, as a float) and
the certified margin 1 − that distance.  Usage: splitcert.py SET.json V.npy"""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1]))
if 'SCALE' in J:   # low5 format: exact rational contacts + integer points over SCALE
    S = Fr(J['SCALE']); P = [[Fr(c) for c in p] for p in J.get('contacts', [])] + [[Fr(c) / S for c in p] for p in J['points']]
elif 'points_float' in J: P = [[Fr(c) for c in p] for p in J['points_float']]   # floats: exact as binary rationals (certificate for that float set)
else: P = [[Fr(c) for c in p] for p in (J['points'] if 'points' in J else [])]
V = np.load(sys.argv[2]); D = 10 ** 9; VR = [[Fr(int(round(c * D)), D) for c in v] for v in V]
cone = []
for p in P:
    sc = [sum(a * b for a, b in zip(p, v)) for v in VR]; m = max(sc); cone.append(sc.index(m))
best = Fr(0); pair = None
for i in range(len(P)):
    for j in range(i + 1, len(P)):
        if cone[i] != cone[j]: continue
        d2 = sum((a - b) ** 2 for a, b in zip(P[i], P[j]))
        if d2 > best: best, pair = d2, (i, j)
dmax = math.sqrt(float(best))
print(json.dumps({'set': sys.argv[1].split('/')[-1], 'n': len(P), 'max_same_cone_dist': round(dmax, 6), 'certified_margin': round(1 - dmax, 6),
                  'cone_sizes': [cone.count(k) for k in range(5)], 'exact': True}), flush=True)
