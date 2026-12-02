#!/usr/bin/env python3
"""Dual of the level-2 Lasserre relaxation (see p17_las2.py) for H = Cay(Z_N, ±S) in R^d, x_0 = 0, with an exact rational
facial reduction: edge equations A G = 1 (integer A), G = g0 + B phi with B an exact rational nullspace basis (sympy rref).
Pairing identity, for every symmetric W ((r+1)x(r+1)):
   <Z_Y, Y(W)> + <Z_S, Sym(W)> + <Z_A, Alt(W)> + sum_f ( <Z_f, L_f(W)> + lam_f a_f(W) ) = <R, W>,
   R = C^T K C + sym(C^T k e0^T) + c0 E00,  C = [g0 | B].
Certificate: Z's >= 0, lam >= 0, kappa > 0, Z_W := -R - kappa E00 >= 0  (then no feasible W, hence no realisation).
This script solves: max kappa s.t. Z_W >= eta I, normalisation sum lam + sum tr Z_f = 1; saves everything to OUT.npz.
Normalisation: total dual trace mass = 1 (tr Z_Y + tr Z_S + tr Z_A + sum tr Z_f + sum lam).
Usage: sos_dual.py GRAPHSPEC d eta SOLVER OUT.npz   (GRAPHSPEC: see graphspec.py; vertex 0 is put at the origin)"""
import sys, json, time, numpy as np, cvxpy as cp, scipy.sparse as sp
from fractions import Fraction
import sympy
t0 = time.time()
from graphspec import parse
SPEC, d, eta, SOLVER, OUT = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
N, EDGES = parse(SPEC); EDGESET = set(EDGES)
adj = lambda a, b: a != b and (min(a, b), max(a, b)) in EDGESET
n = N - 1
P = [(i, j) for i in range(1, N) for j in range(i, N)]; pid = {p: k for k, p in enumerate(P)}; m = len(P)
gp = lambda i, j: pid[(min(i, j), max(i, j))]
def Dvec(i, j):
    v = np.zeros(m, dtype=int)
    if i == 0: v[gp(j, j)] = 1
    else: v[gp(i, i)] += 1; v[gp(j, j)] += 1; v[gp(i, j)] -= 2
    return v
E_rows = []; NE = []
for i in range(N):
    for j in range(i + 1, N):
        (E_rows if adj(i, j) else NE).append(Dvec(i, j))
A = sympy.Matrix(np.array(E_rows).tolist())
aug = A.row_join(sympy.ones(A.rows, 1))
R_, piv = aug.rref()
if A.cols in piv: raise SystemExit('edge equations inconsistent')
free = [c for c in range(A.cols) if c not in piv]
g0 = [sympy.Integer(0)] * A.cols
for r_i, c in enumerate(piv): g0[c] = R_[r_i, A.cols]
Bcols = []
for f in free:
    v = [sympy.Integer(0)] * A.cols; v[f] = sympy.Integer(1)
    for r_i, c in enumerate(piv): v[c] = -R_[r_i, f]
    Bcols.append(v)
r = len(free)
Cex = [[g0[p]] + [Bcols[k][p] for k in range(r)] for p in range(m)]           # exact rational C (m x (r+1))
C = np.array([[float(x) for x in row] for row in Cex])
print(json.dumps({'m': m, 'r': r, 'nonedges': len(NE), 'exact_C_sec': round(time.time() - t0, 1)}), flush=True)
# dual variables
ZY = cp.Variable((n, n), PSD=True)
sym = [(i, j) for i in range(1, N) for j in range(i, N)]; ns = len(sym)
alt = [(i, j) for i in range(1, N) for j in range(i + 1, N)]; na = len(alt)
ZS = cp.Variable((ns, ns), PSD=True); ZA = cp.Variable((na, na), PSD=True)
Zf = [cp.Variable((n, n), PSD=True) for _ in NE]; lam = cp.Variable(max(len(NE), 1), nonneg=True); kappa = cp.Variable()
# K (m x m) and k (m) as sparse linear maps of the dual entries
def scatter_K(rows_cols_coef, Zvar, shape):
    # rows_cols_coef: list of (zi, zj, p, q, coef): K[p,q] += coef * Z[zi,zj]
    zi = np.array([t[0] for t in rows_cols_coef]); zj = np.array([t[1] for t in rows_cols_coef])
    pq = np.array([t[2] * m + t[3] for t in rows_cols_coef]); cf = np.array([t[4] for t in rows_cols_coef], float)
    M = sp.csr_matrix((cf, (pq, zi * shape + zj)), shape=(m * m, shape * shape))
    return M @ cp.vec(Zvar, order='C')
terms_S = []
for a, (i, j) in enumerate(sym):
    for b, (k_, l) in enumerate(sym):
        terms_S += [(a, b, gp(i, k_), gp(j, l), 0.5), (a, b, gp(i, l), gp(j, k_), 0.5), (a, b, gp(i, j), gp(k_, l), -1.0 / d)]
terms_A = []
for a, (i, j) in enumerate(alt):
    for b, (k_, l) in enumerate(alt):
        terms_A += [(a, b, gp(i, k_), gp(j, l), 0.5), (a, b, gp(i, l), gp(j, k_), -0.5)]
Kvec = scatter_K(terms_S, ZS, ns) + scatter_K(terms_A, ZA, na)
kvec = 0
# Y block: <ZY, Y(W)> = sum_ij ZY[i-1,j-1] E[G_ij]
Yrows = [(i - 1, j - 1, gp(i, j), 1.0) for i in range(1, N) for j in range(1, N)]
def scatter_k(lst, Zvar, shape):
    zi = np.array([t[0] for t in lst]); zj = np.array([t[1] for t in lst]); pp = np.array([t[2] for t in lst]); cf = np.array([t[3] for t in lst], float)
    M = sp.csr_matrix((cf, (pp, zi * shape + zj)), shape=(m, shape * shape))
    return M @ cp.vec(Zvar, order='C')
kvec = scatter_k(Yrows, ZY, n)
c0 = 0
for t, v in enumerate(NE):
    nz = [(p, int(v[p])) for p in range(m) if v[p] != 0]
    # <Zf, L_f(W)>: sum_kl Zf[k,l] (E[G_kl] - sum_p v_p E[G_p G_kl])
    lin = [(i - 1, j - 1, gp(i, j), 1.0) for i in range(1, N) for j in range(1, N)]
    kvec = kvec + scatter_k(lin, Zf[t], n)
    quad = [(i - 1, j - 1, p, gp(i, j), -float(c)) for i in range(1, N) for j in range(1, N) for (p, c) in nz]
    Kvec = Kvec + scatter_K(quad, Zf[t], n)
    # lam_f a_f(W) = lam_f (W00 - v.E[G])
    kvec = kvec + sp.csr_matrix((np.array([-float(c) for (p, c) in nz]), (np.array([p for (p, c) in nz]), np.zeros(len(nz), int))), shape=(m, 1)) @ cp.reshape(lam[t], (1,))
    c0 = c0 + lam[t]
Kmat = cp.reshape(Kvec, (m, m), order='C')
Ksym = (Kmat + Kmat.T) / 2
e0 = np.zeros((r + 1, 1)); e0[0, 0] = 1
Ct = C.T
Rquad = Ct @ Ksym @ C
klin = Ct @ cp.reshape(kvec, (m, 1))            # (r+1) x 1
Rlin = (klin @ e0.T + e0 @ klin.T) / 2
E00 = np.zeros((r + 1, r + 1)); E00[0, 0] = 1
Rm = Rquad + Rlin + c0 * E00
ZW = -Rm - kappa * E00
tot = cp.trace(ZY) + cp.trace(ZS) + cp.trace(ZA)
if len(NE): tot = tot + cp.sum(lam) + sum(cp.trace(Z) for Z in Zf)
cons = [(ZW + ZW.T) / 2 >> eta * np.eye(r + 1), tot == 1]
prob = cp.Problem(cp.Maximize(kappa), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1)}), flush=True)
prob.solve(solver=SOLVER, verbose=False)
print(json.dumps({'status': prob.status, 'kappa': float(kappa.value) if kappa.value is not None else None, 'sec': round(time.time() - t0, 1)}), flush=True)
np.savez_compressed(OUT, ZY=ZY.value, ZS=ZS.value, ZA=ZA.value, Zf=np.array([Z.value for Z in Zf]) if Zf else np.zeros((0, n, n)), lam=lam.value, kappa=kappa.value, C=C)
json.dump({'g0': [str(x) for x in g0], 'B': [[str(x) for x in col] for col in Bcols], 'spec': SPEC, 'nv': N, 'edges': EDGES}, open(OUT.replace('.npz', '_C.json'), 'w'))
