#!/usr/bin/env python3
"""cex4: JSON body for body_cegar.py: four contacts = tetrahedron with five unit edges and one edge e (p3p4), embedded in
x4 = 0 and centred at its circumcentre (r = circumradius^2; e -> 0 gives the type-3 crux r = 1/3, e = 1 the regular r = 3/8).
Usage: tet_body.py e OUT.json   or   tet_body.py r=0.35 OUT.json (solves for e)"""
import sys, json, numpy as np
from scipy.optimize import brentq
def tet(e):
    D = np.ones((4, 4)) - np.eye(4); D[2, 3] = D[3, 2] = e; D = D ** 2
    J = np.eye(4) - 0.25; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = (V * np.sqrt(np.maximum(w, 0)))[:, -3:]
    A = 2 * (X[1:] - X[0]); b = (X[1:] ** 2).sum(1) - (X[0] ** 2).sum(); c = np.linalg.solve(A, b); X = X - c
    lam = np.linalg.lstsq(np.vstack([X.T, np.ones(4)]), np.r_[0, 0, 0, 1.0], rcond=None)[0]
    return np.c_[X, np.zeros(4)], float((X[0] ** 2).sum()), lam
a = sys.argv[1]
if a.startswith('r='):
    rt = float(a[2:]); e = brentq(lambda e: tet(e)[1] - rt, 1e-6, 1.0)
else: e = float(a)
P, r, lam = tet(e)
assert lam.min() > 0, lam
json.dump({'r': r, 'e': e, 'P': P.tolist(), 'weights': lam.tolist()}, open(sys.argv[2], 'w'))
print(json.dumps({'e': round(e, 6), 'r': round(r, 6), 'weights': np.round(lam, 4).tolist()}))
