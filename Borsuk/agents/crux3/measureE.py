#!/usr/bin/env python3
"""measureE.py (agent crux3): E_T and P_good of exact sets (JSON with 'points') for several T, closed cells (ties: all maximisers count
as the same cell is not used; argmax), 20,000 Haar rotations, seed 12345.  T = 1 counts exact unit pairs only (exact Fractions).
Usage: measureE.py T1,T2,... FILE..."""
import sys, json, numpy as np
from fractions import Fraction as Fr
Ts = [float(t) for t in sys.argv[1].split(',')]
rng = np.random.default_rng(12345); NH = 20000
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
import os
def aligned_dirs(P4, deg, nh, seed=777):   # contact-aligned measure (as tri4.py ALIGN): Procrustes fit + perturbation |S| <= deg
    from itertools import permutations
    from scipy.linalg import expm
    rg = np.random.default_rng(seed); Ph = P4 / np.linalg.norm(P4, axis=1, keepdims=True); bc, bQ = 1e9, None
    for omit in range(5):
        for perm in permutations([k for k in range(5) if k != omit]):
            A_ = V5[list(perm)]; U_, _, Vt_ = np.linalg.svd(Ph.T @ A_); Qc = U_ @ Vt_; cc = np.sum((A_ @ Qc.T - Ph) ** 2)
            if cc < bc: bc, bQ = cc, Qc
    al = np.radians(deg); iu = np.triu_indices(4, 1); Hs = []
    for _ in range(nh):
        w = rg.normal(size=6); w *= al * rg.uniform(0, 1) ** (1 / 6) / np.linalg.norm(w); S_ = np.zeros((4, 4)); S_[iu] = w; Hs.append(expm(S_ - S_.T) @ bQ)
    return np.einsum('kd,ned->nke', V5, np.array(Hs)).astype(np.float32)
for fn in sys.argv[2:]:
    J = json.load(open(fn)); FL = 'points_float' in J
    P = None if FL else [[Fr(c) for c in p] for p in J['points']]; X = np.array(J['points_float']) if FL else np.array([[float(c) for c in p] for p in P]); n = len(X)
    if os.environ.get('ALIGN'): DIRS = aligned_dirs(X[:4], float(os.environ['ALIGN']), NH)
    CL = np.vstack([np.argmax(np.einsum('pd,nkd->pnk', X[s:s + 200].astype(np.float32), DIRS), 2).astype(np.int8) for s in range(0, n, 200)])
    D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); out = {'file': fn.split('/')[-1], 'n': n}
    for T in Ts:
        if T >= 1.0:
            I, J2 = zip(*[(i, j) for i in range(n) for j in range(i + 1, n) if (abs(D[i, j] - 1) <= 1e-9 if FL else (D[i, j] > 0.999999 and sum((a - b) ** 2 for a, b in zip(P[i], P[j])) == 1))]) if n else ([], [])
            I, J2 = np.array(I), np.array(J2)
        else:
            I, J2 = np.nonzero(np.triu(D >= T, 1))
        bad = np.zeros((NH, 5), bool)
        for s in range(0, len(I), 3000):
            same = CL[I[s:s + 3000]] == CL[J2[s:s + 3000]]
            for k in range(5): bad[:, k] |= np.any(same & (CL[I[s:s + 3000]] == k), 0)
        out['E_%s' % T] = round(float(bad.sum(1).mean()), 4)
    print(json.dumps(out), flush=True)
