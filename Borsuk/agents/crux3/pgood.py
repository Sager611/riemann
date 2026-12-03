#!/usr/bin/env python3
# pgood.py (agent crux3): fresh P_good(T) and E1(T) of the central fan over 20,000 Haar rotations (seed 777); env THR (default:
# exact unit pairs).  Reads points / points_float / low5 SCALE format.  Usage: pgood.py FILE...
import sys, json, numpy as np
from fractions import Fraction as Fr
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NH = 20000; M = np.random.default_rng(777).normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
for fn in sys.argv[1:]:
    J = json.load(open(fn)); FL = 'points_float' in J
    if FL: X = np.array(J['points_float'])
    elif 'SCALE' in J:
        S = Fr(J['SCALE']); X = np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    else: X = np.array([[float(Fr(c)) for c in p] for p in J['points']])
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); import os; THR = float(os.environ.get('THR', '0')) or (1 - (1e-9 if (FL or 'SCALE' in J) else 1e-12)); I, Jj = np.nonzero(np.triu(D >= THR, 1))
    CL = np.argmax(np.einsum('pd,nkd->pnk', X.astype(np.float32), DIRS), 2).astype(np.int8)
    bad = np.zeros((NH, 5), bool)
    for s in range(0, len(I), 3000):
        same = CL[I[s:s + 3000]] == CL[Jj[s:s + 3000]]
        for k in range(5): bad[:, k] |= np.any(same & (CL[I[s:s + 3000]] == k), 0)
    print(json.dumps({'set': fn.split('/')[-1], 'n': len(X), 'maxd': round(float(D.max()), 6), 'R2': round(float((X * X).sum(1).max()), 5), 'thr': THR, 'unit_pairs': len(I), 'E1': round(float(bad.sum(1).mean()), 3), 'P_good_1': round(float((~bad.any(1)).mean()), 3)}))
