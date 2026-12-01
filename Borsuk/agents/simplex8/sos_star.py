#!/usr/bin/env python3
"""simplex8: search a degree-2 Positivstellensatz certificate for inequality (*) in sorted x,y coordinates (n = 8).
x_i = lam_0 - lam_i >= 0 (i=1..8), sorted x_1<=...<=x_8; y_i = mu_0 - mu_i sorted y_1>=...>=y_8 (opposite order).
F = <x,y> + x_8 + y_1 - (1+X)(1+Y)/9 >= 0 to prove, on the region
  G_x = 1 + (1+X)^2/9 - |x|^2 - 2 x_8 >= 0,  x_8 - (1+X)/9 >= 0 (main case), ordering; same for y.
Certificate: F - sx*Gx - sy*Gy - sum_{p<=q} C_pq l_p l_q - sum_p c_p l_p - c0 = m^T Z m, Z PSD, all multipliers >= 0.
Usage: sos_star.py [extra: 'G' to allow products l_p*G]"""
import sys, json, numpy as np, cvxpy as cp
n8 = 8; M = 1 + 2 * n8          # monomials m = (1, x1..x8, y1..y8)
def ix(i): return 1 + i          # x_{i+1}
def iy(i): return 1 + n8 + i     # y_{i+1}
def lin(d):                      # dict index->coef -> vector a (polynomial a^T m)
    a = np.zeros(M)
    for k, v in d.items(): a[k] += v
    return a
def sym(a, b): return (np.outer(a, b) + np.outer(b, a)) / 2
e0 = lin({0: 1.0})
X = lin({ix(i): 1.0 for i in range(n8)}); Y = lin({iy(i): 1.0 for i in range(n8)})
# F
AF = np.zeros((M, M))
for i in range(n8): AF += sym(lin({ix(i): 1}), lin({iy(i): 1}))
AF += sym(lin({ix(7): 1, iy(0): 1}), e0)
AF -= sym(e0 + X, e0 + Y) / 9
def Gmat(V, top):
    A = sym(e0, e0) + sym(e0 + V, e0 + V) / 9 - sym(lin({top: 2.0}), e0)
    for k in range(M):
        if V[k] != 0: A[k, k] -= 1.0
    return A
AGx = Gmat(X, ix(7)); AGy = Gmat(Y, iy(0))
L = []   # linear constraint functions >= 0
L.append(lin({ix(0): 1}))
for i in range(1, n8): L.append(lin({ix(i): 1, ix(i - 1): -1}))
L.append(lin({ix(7): 1}) - (e0 + X) / 9)
L.append(lin({iy(7): 1}))
for i in range(n8 - 1, 0, -1): L.append(lin({iy(i - 1): 1, iy(i): -1}))
L.append(lin({iy(0): 1}) - (e0 + Y) / 9)
nL = len(L)
sx, sy, c0 = cp.Variable(nonneg=True), cp.Variable(nonneg=True), cp.Variable(nonneg=True)
pairs = [(p, q) for p in range(nL) for q in range(p, nL)]
C = cp.Variable(len(pairs), nonneg=True); c = cp.Variable(nL, nonneg=True)
Z = cp.Variable((M, M), PSD=True)
useG = len(sys.argv) > 1 and 'G' in sys.argv[1]
expr = AF - sx * AGx - sy * AGy - c0 * sym(e0, e0)
PM = [sym(L[p], L[q]) for p, q in pairs]
expr = expr - sum(C[k] * PM[k] for k in range(len(pairs))) - sum(c[p] * sym(L[p], e0) for p in range(nL))
prob = cp.Problem(cp.Maximize(cp.lambda_min(Z) if False else 0), [expr == Z])
prob.solve(solver=cp.CLARABEL)
print(json.dumps({'status': prob.status, 'sx': float(sx.value) if sx.value is not None else None, 'sy': float(sy.value) if sy.value is not None else None}))
if Z.value is not None:
    w = np.linalg.eigvalsh(Z.value); print('Z eig min/max', w.min(), w.max())
    big = [(pairs[k], round(float(C.value[k]), 5)) for k in range(len(pairs)) if C.value[k] > 1e-6]
    print('C nonzero', len(big), big[:40])
    print('c', np.round(c.value, 5).tolist(), 'c0', float(c0.value))
