#!/usr/bin/env python3
"""simplex8 audit: soundness smoke tests for both certifiers (p7cert, icert): tiny boxes around configurations whose
contact cell has diameter >= 1 must NOT be certified; boxes just above the threshold may be.
Family: 9 unit edges, short edge between labels 1 and 2 (deficit d = s_12), r = (2 + d)/(5 + 3d); threshold r* = 0.3830014.
Also the exact falsifier configuration (r = 0.3807, diameter exactly 1)."""
import json, sys
from fractions import Fraction as F
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
rstar = 0.3830014; dstar = (2 - 5 * rstar) / (3 * rstar - 1)
tests = []
for dd, lab in ((dstar + 0.01, 'family r<r* (diam>1)'), (dstar + 0.002, 'family r<r* (diam>1)'), (dstar - 0.002, 'family r>r* (diam<1)'), (dstar - 0.02, 'family r>r* (diam<1)')):
    s = [0.0] * 10; s[4] = dd; r = (2 + dd) / (5 + 3 * dd); tests.append((lab + ' r=%.6f' % r, s))
D = json.load(open('Borsuk/agents/p7cert/falsifier_points.json')); P = [[F(t) for t in p] for p in D['contacts']]
s = [float(1 - sum((P[a][i] - P[b][i]) ** 2 for i in range(4))) for a, b in PAIRS]; tests.append(('falsifier r=0.3807 (diam = 1)', s))
h = 2.0 ** -24
with open('Borsuk/agents/simplex8/p7audit/smoke.boxes', 'w') as f:
    for lab, s in tests: f.write(json.dumps(dict(label=lab, lo=[max(0.0, v - h) for v in s], hi=[v + h for v in s])) + '\n')
for name, head in (('smoke_p7cert.in', '0.38 %r 200000 0 %d\n'), ('smoke_icert.in', '0.38 %r 200000 %d\n')):
    with open('Borsuk/agents/simplex8/p7audit/' + name, 'w') as f:
        f.write(head % (1.0 / 2048, len(tests)))
        for lab, s in tests: f.write(' '.join(repr(v) for v in [max(0.0, v - h) for v in s] + [v + h for v in s]) + '\n')
for lab, s in tests: print(lab)
