#!/usr/bin/env python3
"""mk_inst4.py (agent crux3): instance JSON for a four-contact outer body Omega = B(0,R) cap_i B(q_i,1) cap {x4 <= ZT}.
Contacts from squared edge lengths (q12,q13,q14,q23,q24,q34), circumcentre at 0, in the hyperplane x4 = 0.
Usage: mk_inst4.py OUT q12 q13 q14 q23 q24 q34 [ZT=0.5]"""
import sys, json, numpy as np
out = sys.argv[1]; q = [float(v) for v in sys.argv[2:8]]; ZT = float(sys.argv[8]) if len(sys.argv) > 8 else 0.5
D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b); X = X - c
r = float(np.mean(np.sum(X ** 2, 1)))
P = np.c_[X, np.zeros(4)]
# barycentric weights of the circumcentre
Aw = np.vstack([X.T, np.ones(4)]); lam = np.linalg.solve(Aw, np.r_[0, 0, 0, 1.0])
inst = {'r': r, 'centers': P.tolist(), 'cuts': [[0, 0, 0, 1, ZT]], 'lam': lam.tolist(), 'sqedges': q}
json.dump(inst, open(out, 'w'))
print(json.dumps({'r': round(r, 6), 'lam': [round(float(v), 4) for v in lam], 'radii': np.round(np.sqrt(np.sum(X ** 2, 1)), 6).tolist()}))
