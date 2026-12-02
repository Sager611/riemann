#!/usr/bin/env python3
"""Memory-lean dual of the level-2 Lasserre relaxation (same certificate shape as sos_dual.py / p17_dual.py), solved with SCS
directly (no cvxpy).  Coefficient identity in the Gram entries G_p (vertex 0 at the origin, p = (i<=j), 1 <= i, j < N):
   Phi(G) + kappa + (1,G)^T W' (1,G) + eta |phi~|^2 - sum_e l_e(G) (D_e(G) - 1) == 0   (all monomials 1, G_p, G_p G_q),
   Phi = <ZY,G> + sum_ab ZS_ab [(G_ik G_jl + G_il G_jk)/2 - G_ij G_kl/d] + sum_ab ZA_ab (G_ik G_jl - G_il G_jk)/2
         + sum_f (1 - D_f(G)) (lam_f + <Zf, G>),
with ZY, ZS, ZA, Zf, W' PSD (margin: eta (1 + sum_{p free} G_p^2) = eta |phi~|^2, as in sos_dual.py), lam >= 0, l_e affine (free), normalisation tr ZY + tr ZS + tr ZA + sum tr Zf + sum lam = 1;
maximise kappa.  Output: OUT.npz (ZY, ZS, ZA, Zf, lam, kappa) + OUT_C.json (exact facial reduction) for sos_round.py.
Usage: sos_dual_scs.py GRAPHSPEC d eta OUT.npz [EPS] [MAXIT]"""
import sys, json, time, math, numpy as np, scipy.sparse as sp, scs, sympy
from graphspec import parse
t0 = time.time()
SPEC, d, eta, OUT = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
EPS = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-7
MAXIT = int(sys.argv[6]) if len(sys.argv) > 6 else 200000
N, EDGES = parse(SPEC); ES = set(EDGES)
adj = lambda a, b: a != b and (min(a, b), max(a, b)) in ES
n = N - 1
P = [(i, j) for i in range(1, N) for j in range(i, N)]; pid = {p: k for k, p in enumerate(P)}; m = len(P)
gp = lambda i, j: pid[(min(i, j), max(i, j))]
def Dsup(a, b):
    if a == 0: return [(gp(b, b), 1.0)]
    return [(gp(a, a), 1.0), (gp(b, b), 1.0), (gp(a, b), -2.0)]
EL = [(a, b) for a in range(N) for b in range(a + 1, N) if adj(a, b)]
NE = [(a, b) for a in range(N) for b in range(a + 1, N) if not adj(a, b)]
# monomial rows: 0 -> 1 ; 1+p -> G_p ; 1+m+tri(p,q) -> G_p G_q (p<=q)
def tri(p, q):
    if p > q: p, q = q, p
    return p * m - p * (p - 1) // 2 + (q - p)
nmono = 1 + m + m * (m + 1) // 2
R1 = lambda p: 1 + p
R2 = lambda p, q: 1 + m + tri(p, q)
rows, cols, vals = [], [], []
col = 0
def add(r, c, v): rows.append(r); cols.append(c); vals.append(v)
SQ2 = math.sqrt(2.0)
# variable layout
iK = col; col += 1
iL = col; col += len(NE)
def svec_idx(k):            # list of (i, j) lower-triangular column-major (SCS order)
    return [(i, j) for j in range(k) for i in range(j, k)]
blocks = []                 # (name, size, start)
def new_block(name, k):
    global col
    blocks.append((name, k, col)); col += k * (k + 1) // 2
new_block('ZY', n)
sym = [(i, j) for i in range(1, N) for j in range(i, N)]; alt = [(i, j) for i in range(1, N) for j in range(i + 1, N)]
new_block('ZS', len(sym)); new_block('ZA', len(alt))
for t in range(len(NE)): new_block('Zf%d' % t, n)
new_block('W', m + 1)
iE = col; col += len(EL) * (m + 1)
nvar = col
print(json.dumps({'m': m, 'nvar': nvar, 'nmono': nmono, 'edges': len(EL), 'nonedges': len(NE)}), flush=True)
# (a) kappa
add(0, iK, 1.0)
# (b) lam_t (1 - D_t)
for t, (a, b) in enumerate(NE):
    add(0, iL + t, 1.0)
    for p, c in Dsup(a, b): add(R1(p), iL + t, -c)
binfo = {name: (k, s) for name, k, s in blocks}
def lin_block(name, extra_D=None):
    k, s = binfo[name]
    for q, (i, j) in enumerate(svec_idx(k)):
        w = 1.0 if i == j else SQ2
        g = gp(i + 1, j + 1)
        add(R1(g), s + q, w)
        if extra_D is not None:
            for p, c in extra_D: add(R2(p, g), s + q, -c * w)
lin_block('ZY')
for t, (a, b) in enumerate(NE): lin_block('Zf%d' % t, Dsup(a, b))
def quad_block(name, rws, kind):
    k, s = binfo[name]
    for q, (A, B) in enumerate(svec_idx(k)):
        w = 1.0 if A == B else SQ2
        (i, j), (kk, l) = rws[A], rws[B]
        if kind == 'S':
            add(R2(gp(i, kk), gp(j, l)), s + q, w / 2); add(R2(gp(i, l), gp(j, kk)), s + q, w / 2); add(R2(gp(i, j), gp(kk, l)), s + q, -w / d)
        else:
            add(R2(gp(i, kk), gp(j, l)), s + q, w / 2); add(R2(gp(i, l), gp(j, kk)), s + q, -w / 2)
quad_block('ZS', sym, 'S'); quad_block('ZA', alt, 'A')
# (g) W' : index 0 <-> 1, index 1+p <-> G_p
k, s = binfo['W']
for q, (A, B) in enumerate(svec_idx(k)):
    if A == B:
        add(0 if A == 0 else R2(A - 1, A - 1), s + q, 1.0)
    elif B == 0:
        add(R1(A - 1), s + q, SQ2)
    else:
        add(R2(A - 1, B - 1), s + q, SQ2)
# (h) - l_e (D_e - 1), l_e = a_e0 + sum_p a_ep G_p
for e, (a, b) in enumerate(EL):
    base = iE + e * (m + 1); D = Dsup(a, b)
    add(0, base, 1.0)
    for qq, c in D: add(R1(qq), base, -c)
    for p in range(m):
        add(R1(p), base + 1 + p, 1.0)
        for qq, c in D: add(R2(p, qq), base + 1 + p, -c)
# exact facial reduction (same as sos_dual.py) for sos_round.py
Arows = []
for (a, bb) in EL:
    v = [0] * m
    for p, cc in Dsup(a, bb): v[p] += int(cc)
    Arows.append(v)
Am = sympy.Matrix(Arows); aug = Am.row_join(sympy.ones(Am.rows, 1)); Rr, piv = aug.rref()
free = [cc for cc in range(m) if cc not in piv]
g0 = [sympy.Integer(0)] * m
for ri, cc in enumerate(piv): g0[cc] = Rr[ri, m]
Bcols = []
for f in free:
    v = [sympy.Integer(0)] * m; v[f] = sympy.Integer(1)
    for ri, cc in enumerate(piv): v[cc] = -Rr[ri, f]
    Bcols.append(v)
Aeq = sp.csr_matrix((vals, (rows, cols)), shape=(nmono, nvar))
# margin eta |phi~|^2 on the facially reduced space: phi = free Gram entries (rref basis: g0 = 0 and B = I there)
beq = np.zeros(nmono); beq[0] -= eta
for p in free: beq[R2(p, p)] -= eta
# normalisation row
nr, nc, nv = [], [], []
for t in range(len(NE)): nc.append(iL + t); nv.append(1.0)
for name, kb, sb in blocks:
    if name == 'W': continue
    for q, (i, j) in enumerate(svec_idx(kb)):
        if i == j: nc.append(sb + q); nv.append(1.0)
Anorm = sp.csr_matrix((nv, ([0] * len(nc), nc)), shape=(1, nvar))
# cones: z rows (identity + normalisation), l rows (lam >= 0), s rows (each PSD block)
Al = sp.csr_matrix((-np.ones(len(NE)), (np.arange(len(NE)), iL + np.arange(len(NE)))), shape=(len(NE), nvar))
psd_rows = []; sizes = []
for name, kb, sb in blocks:
    L = kb * (kb + 1) // 2
    psd_rows.append(sp.csr_matrix((-np.ones(L), (np.arange(L), sb + np.arange(L))), shape=(L, nvar))); sizes.append(kb)
A = sp.vstack([Aeq, Anorm, Al] + psd_rows).tocsc()
b = np.concatenate([beq, [1.0], np.zeros(len(NE)), np.zeros(sum(k * (k + 1) // 2 for k in sizes))])
c = np.zeros(nvar); c[iK] = -1.0
print(json.dumps({'built_sec': round(time.time() - t0, 1), 'A_nnz': int(A.nnz), 'rows': A.shape[0]}), flush=True)
solver = scs.SCS({'A': A, 'b': b, 'c': c}, {'z': nmono + 1, 'l': len(NE), 's': sizes}, eps_abs=EPS, eps_rel=EPS, max_iters=MAXIT, verbose=False)
sol = solver.solve()
x = sol['x']
print(json.dumps({'status': sol['info']['status'], 'kappa': float(x[iK]), 'iters': int(sol['info']['iter']), 'sec': round(time.time() - t0, 1)}), flush=True)
def unsvec(name):
    kb, sb = binfo[name]; M = np.zeros((kb, kb))
    for q, (i, j) in enumerate(svec_idx(kb)):
        v = x[sb + q]
        if i == j: M[i, i] = v
        else: M[i, j] = M[j, i] = v / SQ2
    return M
C = np.array([[float(g0[p])] + [float(Bcols[k][p]) for k in range(len(Bcols))] for p in range(m)])
np.savez_compressed(OUT, ZY=unsvec('ZY'), ZS=unsvec('ZS'), ZA=unsvec('ZA'), Zf=np.array([unsvec('Zf%d' % t) for t in range(len(NE))]),
                    lam=np.array(x[iL:iL + len(NE)]), kappa=float(x[iK]), C=C, Wmin=float(np.linalg.eigvalsh(unsvec('W')).min()))
json.dump({'g0': [str(v) for v in g0], 'B': [[str(v) for v in col_] for col_ in Bcols], 'spec': SPEC, 'nv': N, 'edges': EDGES}, open(OUT.replace('.npz', '_C.json'), 'w'))
print(json.dumps({'saved': OUT, 'sec': round(time.time() - t0, 1)}), flush=True)
