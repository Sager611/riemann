#!/usr/bin/env python3
"""efreed38.py (agent ub38): X-free union bound E_free = E_Q #{k : diam(C_k(Q) cap K) >= 1} with numerical diameters (bodydiam38)
for K = B(0,R) cap B(p_a,1) cap extra half-spaces / balls given on the command line.
Usage: efreed38.py MODE r NROT CUT  (CUT: none | zge:beta (y_4 >= -beta) | zle:beta (y_4 <= beta))"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
from geo38 import reg_tet, short_vertex
from bodydiam38 import diam
mode, r, NROT, CUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
P = reg_tet(r) if mode == 'reg' else short_vertex(r)
balls = [(np.zeros(4), r)] + [(p, 1.0) for p in P]
cut = []
if CUT.startswith('zge'): cut = [(np.array([0, 0, 0, -1.0]), float(CUT.split(':')[1]))]
if CUT.startswith('zle'): cut = [(np.array([0, 0, 0, 1.0]), float(CUT.split(':')[1]))]
rng = np.random.default_rng(21); Qs = haar(NROT, rng)
cnt = np.zeros(NROT); dmx = []
for n in range(NROT):
    A = V5 @ Qs[n].T
    for k in range(5):
        hs = [(A[j] - A[k], 0.0) for j in range(5) if j != k] + cut
        d = diam(balls, hs, rng, ns=30, polish=4)[0]
        if d >= 1 - 1e-9: cnt[n] += 1
        dmx.append(d)
print('mode %s r %.4f CUT %s NROT %d: E_free ~ %.3f (lower est.), P(all cells < 1) %.3f, cell diam quantiles %s' % (
    mode, r, CUT, NROT, cnt.mean(), (cnt == 0).mean(), np.round(np.quantile(dmx, [0.1, 0.5, 0.9]), 4)), flush=True)

