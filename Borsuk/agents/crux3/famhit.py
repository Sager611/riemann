#!/usr/bin/env python3
"""famhit.py (agent crux3): how many members of a finite family F does an exact set X block?  Member V is blocked if some exact unit
pair of X lies in one closed cell of V (float membership with tolerance 1e-9).  Usage: famhit.py FAMILY.json SET.json ..."""
import sys, json, numpy as np
from fractions import Fraction as Fr
F = [np.array(V) for V in json.load(open(sys.argv[1]))['family']]
for fn in sys.argv[2:]:
    J = json.load(open(fn)); X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); U = [tuple(u) for u in J['unit_pairs']]
    hits = []
    for V in F:
        S = X @ V.T; mx = S.max(1); inc = S >= mx[:, None] - 1e-9          # closed-cell membership
        hits.append(any((inc[i] & inc[j]).any() for i, j in U))
    print(json.dumps({'set': fn.split('/')[-1], 'n': len(X), 'blocked': int(sum(hits)), 'of': len(F), 'pattern': ''.join('1' if h else '0' for h in hits)}), flush=True)
