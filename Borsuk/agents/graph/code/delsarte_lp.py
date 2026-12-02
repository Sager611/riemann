#!/usr/bin/env python3
"""Delsarte-type LP for rank-d strict vector colourings of a rank-3 (strongly regular) graph.
Unit vectors u_i in R^d with <u_i,u_j> <= -t on edges.  For every k the matrix [C_k(<u_i,u_j>)] (Gegenbauer C_k^{(d-2)/2},
Schoenberg) is PSD; averaging over an arc-transitive automorphism group whose orbitals are {diag, edges, non-edges} gives
c_k(1) I + a_k A + b_k B  PSD, a_k = mean of C_k over edge inner products, b_k over non-edge ones.  Eigenvalues of A: (K, r, s),
of B = J - I - A: (N-1-K, -1-r, -1-s).  LP over discretised distributions mu_E on [-1,-t], mu_N on [-1,1].
Usage: delsarte_lp.py N K r s d t KMAX GRID"""
import sys, json, numpy as np
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer
N, Kd, r, s, d, t, KMAX, GRID = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
lam = (d - 2) / 2.0
def C(k, x):
    if lam == 0: return np.cos(k * np.arccos(np.clip(x, -1, 1)))     # Chebyshev T for d = 2
    return eval_gegenbauer(k, lam, x)
tE = np.linspace(-1, -t, GRID); tN = np.linspace(-1, 1, 2 * GRID)
eig = [(Kd, N - 1 - Kd), (r, -1 - r), (s, -1 - s)]
A_ub = []; b_ub = []
for k in range(1, KMAX + 1):
    ck1 = C(k, 1.0); ce = C(k, tE); cn = C(k, tN)
    for (ea, eb) in eig:
        # -(ck1 + ea * sum wE ce + eb * sum wN cn) <= 0
        A_ub.append(np.concatenate([-ea * ce, -eb * cn])); b_ub.append(ck1)
A_eq = [np.concatenate([np.ones(GRID), np.zeros(2 * GRID)]), np.concatenate([np.zeros(GRID), np.ones(2 * GRID)])]
res = linprog(np.zeros(3 * GRID), A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=np.array(A_eq), b_eq=[1, 1], bounds=[(0, None)] * (3 * GRID), method='highs')
print(json.dumps({'N': N, 'd': d, 't': t, 'KMAX': KMAX, 'grid': GRID, 'status': int(res.status), 'feasible': bool(res.status == 0)}))
