#!/usr/bin/env python3
"""apexE.py (agent crux3): E1 of an exact set for central simplex fans with a RANDOM APEX p uniform in the ball B(0, rho) (rotation Haar),
fresh sample.  Tests whether averaging over apex shifts gives UB more room than the circumcentre apex.  Usage: apexE.py rho1,rho2 FILE..."""
import sys, json, numpy as np
from fractions import Fraction as Fr
rhos = [float(t) for t in sys.argv[1].split(',')]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NH = 20000; rng = np.random.default_rng(12345); M = rng.normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
G = rng.normal(size=(NH, 4)); G /= np.linalg.norm(G, axis=1, keepdims=True); G *= rng.uniform(0, 1, (NH, 1)) ** 0.25
for fn in sys.argv[2:]:
    J = json.load(open(fn)); X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); U = np.array(J['unit_pairs'])
    out = {'file': fn.split('/')[-1]}
    for rho in rhos:
        P = G * rho; CL = np.argmax(np.einsum('npd,nkd->pnk', X[None] - P[:, None, :], DIRS), 2)
        bad = np.zeros((NH, 5), bool)
        for i, j in U:
            same = CL[i] == CL[j]; bad[np.flatnonzero(same), CL[i][same]] = True
        out['E1_rho_%s' % rho] = round(float(bad.sum(1).mean()), 4)
    print(json.dumps(out), flush=True)
