#!/usr/bin/env python3
"""famseed.py (agent crux3): exactify a famblock.py blocking set (round RD of LOG.json) into an ub4x START seed: for each pair
(a_i, b_i): a_i rounded to 10^-12, b_i = a_i + exact rational unit vector along b_i − a_i (stays in the convex cell and in Ω); exact
checks (strictly inside the ball, within 1 of every contact, all distances ≤ 1, pairs exactly unit); cell membership of both points
of pair i in one cell of family member i (floats, margin).  Usage: famseed.py CONF LOG.json RD OUT.json"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, numpy as np
from fractions import Fraction as Fr
CONF, LOG, RD, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
saved = list(sys.argv); sys.argv = ['cert4u.py', '/dev/null', CONF, '1', '1', (_paths_os.path.join(_paths_tmp(), 'crux3_fs'))]
src = open('Borsuk/agents/crux3/cert4u.py').read().split("Qf = np.array")[0].replace("Y = np.load(sys.argv[1])[:, :4];", "Y = None;")
g = {}; exec(compile(src, 'cert4u_head', 'exec'), g); sys.argv = saved
Q, R2 = g['Q'], g['R2']
J = json.load(open(LOG)); rec = [x for x in J['log'] if x['round'] == RD][0]; X = np.array(rec['blocking_set']); Fm = [np.array(V) for V in J['family'][:rec['family_before']]]
def rat_unit(v, D=10 ** 12):
    v = np.asarray(v, float) / np.linalg.norm(v); sg = 1.0 if v[3] < 0.5 else -1.0; w = v.copy(); w[3] *= sg
    tt = [Fr(int(round(w[k] / (1 - w[3]) * D)), D) for k in range(3)]; n2 = sum(c * c for c in tt)
    u = [2 * c / (n2 + 1) for c in tt] + [(n2 - 1) / (n2 + 1)]; u[3] *= int(sg); return u
D = 10 ** 12; W = []; pairs = []
for i in range(len(X) // 2):
    a, b = X[2 * i], X[2 * i + 1]; aE = [Fr(int(round(x * D)), D) for x in a]; bE = [x + y for x, y in zip(aE, rat_unit(b - a))]
    pairs.append((4 + len(W), 5 + len(W))); W += [aE, bE]
d2 = lambda u, v: sum((x - y) ** 2 for x, y in zip(u, v))
ok = all(sum(x * x for x in w) < R2 for w in W) and all(d2(w, q) <= 1 for w in W for q in Q) and all(d2(W[p], W[q]) <= 1 for p in range(len(W)) for q in range(p + 1, len(W)))
cells_ok = True
for i, V in enumerate(Fm):
    A = np.array([float(x) for x in W[2 * i]]); Bp = np.array([float(x) for x in W[2 * i + 1]]); sa = V @ A; sb = V @ Bp
    cells_ok &= any(sa[k] >= sa.max() - 1e-8 and sb[k] >= sb.max() - 1e-8 for k in range(5))     # a common CLOSED cell (1e-8 tolerance)
pts = [list(q) for q in Q] + W
json.dump({'R2': str(R2), 'conf': CONF, 'points': [[str(x) for x in p] for p in pts], 'unit_pairs': [list(p) for p in pairs], 'family_size': len(Fm)}, open(OUT, 'w'))
print(json.dumps({'out': OUT, 'exact_ok': bool(ok), 'cells_ok': bool(cells_ok), 'n': len(pts), 'family_blocked': len(Fm)}), flush=True)
