#!/usr/bin/env python3
"""efreec38.py (agent ub38): X-free union bound with cell diameters from cert4 (M query: certified UB >= max distance, LB).
Omega = B(0,R) cap B(p_a,1) (four contacts) cap {y_4 >= -beta} (beta < 0 means no half-space); cell k of rotation Q:
<x, Qv_j - Qv_k> <= 0 (j != k). E_free_UB counts cells with UB >= 1 (upper estimate of E_free), E_free_LB counts LB >= 1.
Usage: efreec38.py MODE r beta NROT [tol]"""
import sys, subprocess, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
from geo38 import reg_tet, short_vertex
mode, r, beta, NROT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); tol = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-4
P = reg_tet(r) if mode == 'reg' else short_vertex(r); R = np.sqrt(r)
rng = np.random.default_rng(8); Qs = haar(NROT, rng)
CERT = __file__.rsplit('/', 1)[0] + '/../../.scratch/cert4'
lines = [str(5 * NROT)]
for n in range(NROT):
    A = V5 @ Qs[n].T
    for k in range(5):
        hs = [(A[j] - A[k], 0.0) for j in range(5) if j != k]
        if beta >= 0: hs.append((np.array([0, 0, 0, -1.0]), beta))
        lines.append('%d %d' % (5, len(hs)))
        lines.append('0 0 0 0 %.17g' % r)
        for p in P: lines.append('%.17g %.17g %.17g %.17g 1' % tuple(p))
        for a, b in hs: lines.append('%.17g %.17g %.17g %.17g %.17g' % (a[0], a[1], a[2], a[3], b))
lines.append(str(5 * NROT))
for i in range(5 * NROT): lines.append('M %d %d %g %.17g 200000' % (i, i, tol, R + 1e-9))
out = subprocess.run([CERT], input='\n'.join(lines) + '\n', capture_output=True, text=True).stdout.split('\n')
res = [l.split() for l in out if l.startswith('ok')]
assert len(res) == 5 * NROT, (len(res), out[:5])
UB = np.array([float(x[1]) for x in res]).reshape(NROT, 5); LB = np.array([float(x[2]) for x in res]).reshape(NROT, 5)
print('mode %s r %.4f beta %.3f NROT %d: E_free in [%.3f, %.3f] (cells LB>=1 / UB>=1), P(all cells UB<1) = %.3f, max cell diam median %.4f' % (
    mode, r, beta, NROT, (LB >= 1).sum(1).mean(), (UB >= 1).sum(1).mean(), (UB < 1).all(1).mean(), np.median(UB.max(1))))

