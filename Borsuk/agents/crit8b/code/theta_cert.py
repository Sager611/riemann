#!/usr/bin/env python3
"""Exact upper bound theta(complement of H) <= T (Lemma V+ screen passes iff theta(H-bar) <= d+1).
Dual of theta(G) = max{<J,B>: B psd, tr B = 1, B_ij = 0 on E(G)}:  theta(G) <= t if t I - J + Y psd for some symmetric Y
supported on E(G).  Here G = complement of H, so Y lives on the NON-edges of H.  Numerical SDP (cvxpy/SCS), rounding to
rationals (denominator DEN), exact LDL^T check of T I - J + Y in Fractions.
Usage: theta_cert.py GRAPH.jsonl T DEN OUT.json"""
import sys, json, numpy as np, cvxpy as cp
from fractions import Fraction
fn, T, DEN, OUT = sys.argv[1], Fraction(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rec = json.loads(open(fn).readline()); N = rec['nv']; E = {tuple(sorted(e)) for e in rec['edges']}
NE = [(i, j) for i in range(N) for j in range(i + 1, N) if (i, j) not in E]
y = cp.Variable(len(NE)); t = cp.Variable()
Y = 0
M = np.zeros((N, N))
import scipy.sparse as sp
rows = []; 
Ymat = cp.Variable((N, N), symmetric=True)
cons = [Ymat[i, j] == 0 for i in range(N) for j in range(i, N) if (i, j) in E or i == j]
cons += [t * np.eye(N) - np.ones((N, N)) + Ymat >> 0]
prob = cp.Problem(cp.Minimize(t), cons); prob.solve(solver=cp.SCS, eps=1e-9, max_iters=200000)
theta_num = float(t.value)
Yn = Ymat.value
# rational certificate at level T (> theta_num): rounding Y and checking T I - J + Y psd exactly
Yr = [[Fraction(0)] * N for _ in range(N)]
for i, j in NE:
    v = Fraction(round(Yn[i, j] * DEN), DEN); Yr[i][j] = v; Yr[j][i] = v
Mx = [[(T if i == j else 0) - 1 + Yr[i][j] for j in range(N)] for i in range(N)]
def ldl_psd(M):
    n = len(M); A = [row[:] for row in M]; piv = []
    for k in range(n):
        p = A[k][k]
        if p < 0: return False, k
        if p == 0:
            if any(A[k][j] != 0 for j in range(k + 1, n)): return False, k
            piv.append(p); continue
        piv.append(p)
        for i in range(k + 1, n):
            if A[i][k] == 0: continue
            f = A[i][k] / p
            for j in range(k + 1, n): A[i][j] -= f * A[k][j]
    return True, min(piv)
ok, info = ldl_psd(Mx)
json.dump({'graph': rec.get('name'), 'T': str(T), 'theta_numeric': theta_num, 'support': 'non-edges of H', 'Y': {'%d,%d' % (i, j): str(Yr[i][j]) for i, j in NE if Yr[i][j] != 0}, 'psd_exact': ok}, open(OUT, 'w'))
print(json.dumps({'theta_numeric': theta_num, 'T': str(T), 'psd_exact': ok, 'min_pivot': str(info) if ok else None}))
