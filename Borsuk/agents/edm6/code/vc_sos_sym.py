#!/usr/bin/env python3
"""Z_q-symmetric level-2 SOS dual for RANK-d VECTOR COLOURINGS of a circulant H = Cay(Z_q, +-S):
unit vectors a_0..a_{q-1} in R^d with <a_u, a_v> <= -TH on every edge uv (TH = 1/d by default).
Adapted from agents/graph/code/circ_sos_sym.py (same orbit bookkeeping, Fourier blocks, even-q identification 'nu').
Gram entries G_(i,delta) = <a_i, a_{i+delta}>, delta = 0..k2.  Certificate (translation-invariant orbit sums):
  Phi = sum zs S + sum za A + sum_{edge orbits e} Sum_i g_e,i (lam_e + <Ze, G>) [+ sum lam2 g_e,i g_f,j  (SA)]
  Phi + kappa + (1,G)^T W (1,G) - Sum_i l(G)_i (G_ii - 1) [- nu-identification] == 0,   g_e = -TH - G_(0,e) >= 0.
On a feasible configuration Phi >= 0 and the multiplier terms vanish, so 0 <= -kappa - (1,G)^T W (1,G) < 0 if kappa > 0, W >= 0.
Usage: vc_sos_sym.py q S(comma) d TH eta SOLVER OUT.npz [SA]"""
import sys, json, time, math, numpy as np, scipy.sparse as sp, cvxpy as cp
from fractions import Fraction
t0 = time.time()
q, S, d = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3])
TH = float(Fraction(sys.argv[4])); eta = float(sys.argv[5]); SOLVER = sys.argv[6]; OUT = sys.argv[7]
SA = len(sys.argv) > 8 and sys.argv[8] == 'SA'
EQ = len(sys.argv) > 8 and sys.argv[8] == 'EQ'      # edges as equalities <a_u,a_v> = -TH (exact)
k2 = q // 2; kt = (q - 1) // 2; EVEN = (q % 2 == 0)
SS = {s % q for s in S} | {(-s) % q for s in S}
E_orb = [dl for dl in range(1, k2 + 1) if dl in SS]
def pair(a, b):
    a %= q; b %= q
    if a == b: return (a, 0)
    dl = (b - a) % q
    return (a, dl) if dl <= k2 else (b, (a - b) % q)
def quad_rep(p1, p2):
    (i1, d1), (i2, d2) = p1, p2
    return min((d1, d2, (i2 - i1) % q), (d2, d1, (i1 - i2) % q))
eq = {('c',): 0}
for dl in range(k2 + 1): eq[('l', dl)] = len(eq)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            r = quad_rep((0, d1), (tau, d2))
            if ('q',) + r not in eq: eq[('q',) + r] = len(eq)
neq = len(eq)
def mono_eq(m):
    if len(m) == 0: return eq[('c',)]
    if len(m) == 1: return eq[('l', m[0][1])]
    return eq[('q',) + quad_rep(m[0], m[1])]
def STAB(m):
    if len(m) == 0: return q
    if len(m) == 2 and EVEN and m[0][1] == m[1][1] and (m[1][0] - m[0][0]) % q == q // 2: return 2
    return 1
cols = {}; ncol = 0
def block(name, size):
    global ncol
    cols[name] = (ncol, size); ncol += size
block('kappa', 1)
block('zs', (k2 + 1) ** 2 * q); block('za', k2 * k2 * q); block('w', (k2 + 1) ** 2 * q); block('w0', k2 + 1); block('w00', 1)
for e_ in E_orb:
    if EQ: block(('leq', e_), 1 + (k2 + 1) * q)
    else: block(('ze', e_), q * q); block(('lam', e_), 1)
SAL = []
if SA:
    for i1, e1 in enumerate(E_orb):
        for e2 in E_orb[i1:]:
            for tau in range(q):
                SAL.append((e1, e2, tau))
    block('lam2', len(SAL))
block('unit', 1 + (k2 + 1) * q)
if EVEN: block('nu', 1 + (k2 + 1) * q)
zs_idx = lambda d1, d2, tau: cols['zs'][0] + (d1 * (k2 + 1) + d2) * q + tau
za_idx = lambda d1, d2, tau: cols['za'][0] + ((d1 - 1) * k2 + (d2 - 1)) * q + tau
w_idx = lambda d1, d2, tau: cols['w'][0] + (d1 * (k2 + 1) + d2) * q + tau
pidx = lambda p: p[0] * (k2 + 1) + p[1]
R, C, Vv = [], [], []
def add_poly(col, poly, orbit=True):
    for c, m in poly:
        R.append(mono_eq(m)); C.append(col); Vv.append(c * (STAB(m) if orbit else 1))
add_poly(cols['kappa'][0], [(1.0, ())], orbit=False)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            a, b, c_, e_ = 0, d1, tau, tau + d2
            add_poly(zs_idx(d1, d2, tau), [(0.5, (pair(a, c_), pair(b, e_))), (0.5, (pair(a, e_), pair(b, c_))), (-1.0 / d, (pair(a, b), pair(c_, e_)))])
            if d1 >= 1 and d2 >= 1:
                add_poly(za_idx(d1, d2, tau), [(0.5, (pair(a, c_), pair(b, e_))), (-0.5, (pair(a, e_), pair(b, c_)))])
            add_poly(w_idx(d1, d2, tau), [(1.0, ((0, d1), (tau % q, d2)))])
for dl in range(k2 + 1): add_poly(cols['w0'][0] + dl, [(2.0, ((0, dl),))])
add_poly(cols['w00'][0], [(1.0, ())], orbit=False)
def gpoly(i, e):            # g = -TH - G_(i, i+e)
    return [(-TH, ()), (-1.0, (pair(i, i + e),))]
for e_ in E_orb:
    if EQ:
        base = cols[('leq', e_)][0]; g = gpoly(0, e_)
        add_poly(base, g)
        for i in range(q):
            for dl in range(k2 + 1):
                p = (i, dl); add_poly(base + 1 + pidx(p), [(c, m + (p,)) for c, m in g])
        continue
    base = cols[('ze', e_)][0]
    for a in range(q):
        for b in range(q):
            pab = pair(a, b)
            add_poly(base + a * q + b, [(-TH, (pab,)), (-1.0, (pair(0, e_), pab))])
    add_poly(cols[('lam', e_)][0], gpoly(0, e_))
for k, (e1, e2, tau) in enumerate(SAL):
    g1 = gpoly(0, e1); g2 = gpoly(tau, e2)
    prod = []
    for c1, m1 in g1:
        for c2, m2 in g2:
            prod.append((c1 * c2, m1 + m2))
    add_poly(cols['lam2'][0] + k, prod)
# unit multiplier: - l(G) (G_00 - 1), l = c0 + sum_p c_p G_p
base = cols['unit'][0]; un = [(1.0, ((0, 0),)), (-1.0, ())]
add_poly(base, [(-c, m) for c, m in un])
for i in range(q):
    for dl in range(k2 + 1):
        p = (i, dl); add_poly(base + 1 + pidx(p), [(-c, m + (p,)) for c, m in un])
if EVEN:
    base = cols['nu'][0]; dup = [(1.0, ((0, k2),)), (-1.0, ((k2, k2),))]
    add_poly(base, [(-c, m) for c, m in dup])
    for i in range(q):
        for dl in range(k2 + 1):
            p = (i, dl); add_poly(base + 1 + pidx(p), [(-c, (m[0], p)) for c, m in dup])
Aeq = sp.csr_matrix((Vv, (R, C)), shape=(neq, ncol))
print(json.dumps({'q': q, 'd': d, 'TH': TH, 'SA': SA, 'neq': neq, 'ncol': ncol, 'nnz': int(Aeq.nnz), 'sec': round(time.time() - t0, 1)}), flush=True)
x = cp.Variable(ncol)
cons = [Aeq @ x == 0]
th = 2 * np.pi / q
def fourier_blocks(idxf, dims, extra=None):
    n = len(dims)
    B0 = cp.Variable((n + (1 if extra else 0), n + (1 if extra else 0)), symmetric=True)
    Bt = [cp.Variable((n, n), hermitian=True) for _ in range(kt)]
    Bh = cp.Variable((n, n), symmetric=True) if EVEN else None
    cs = []; off = 1 if extra else 0
    for tau in range(q):
        cosv = np.array([np.cos(th * t * tau) for t in range(1, kt + 1)]); sinv = np.array([np.sin(th * t * tau) for t in range(1, kt + 1)])
        M = B0[off:, off:] + 2 * sum(cp.real(Bt[t]) * cosv[t] + cp.imag(Bt[t]) * sinv[t] for t in range(kt))
        if EVEN: M = M + Bh * (1.0 if tau % 2 == 0 else -1.0)
        idx = np.array([[idxf(dims[i], dims[j], tau) for j in range(n)] for i in range(n)])
        cs.append(cp.reshape(x[idx.ravel()], (n, n), order='C') == M / q)
    return B0, Bt + ([Bh] if EVEN else []), cs
dS = list(range(k2 + 1)); dA = list(range(1, k2 + 1))
ZS0, ZSt, c1 = fourier_blocks(zs_idx, dS)
ZA0, ZAt, c2 = fourier_blocks(za_idx, dA)
W0, Wt, c3 = fourier_blocks(w_idx, dS, extra=True)
cons += c1 + c2 + c3
cons += [ZS0 >> 0, ZA0 >> 0] + [B >> 0 for B in ZSt + ZAt]
cons += [W0 >> eta * np.eye(k2 + 2)] + [B >> eta * np.eye(k2 + 1) for B in Wt]
cons += [W0[0, 0] == x[cols['w00'][0]]] + [W0[0, 1 + dl] == math.sqrt(q) * x[cols['w0'][0] + dl] for dl in range(k2 + 1)]
norm = cp.trace(ZS0) + 2 * sum(cp.real(cp.trace(B)) for B in ZSt) + cp.trace(ZA0) + 2 * sum(cp.real(cp.trace(B)) for B in ZAt)
for e_ in ([] if EQ else E_orb):
    b0 = cols[('ze', e_)][0]
    Ze = cp.reshape(x[b0:b0 + q * q], (q, q), order='C')
    cons += [Ze == Ze.T, Ze >> 0, x[cols[('lam', e_)][0]] >= 0]
    norm = norm + cp.trace(Ze) + x[cols[('lam', e_)][0]]
if SA:
    b0, n2 = cols['lam2']; cons += [x[b0:b0 + n2] >= 0]; norm = norm + cp.sum(x[b0:b0 + n2])
cons += [norm == 1]
prob = cp.Problem(cp.Maximize(x[cols['kappa'][0]]), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1)}), flush=True)
if SOLVER == 'SCS':
    prob.solve(solver='SCS', eps_abs=1e-8, eps_rel=1e-8, max_iters=500000, verbose=False)
else:
    prob.solve(solver=SOLVER, verbose=False)
kap = x.value[cols['kappa'][0]] if x.value is not None else None
print(json.dumps({'status': prob.status, 'kappa': kap, 'sec': round(time.time() - t0, 1)}), flush=True)
if x.value is not None:
    np.savez_compressed(OUT, x=x.value, q=q, S=np.array(S), d=d, TH=sys.argv[4], SA=SA, cols=json.dumps({str(k): v for k, v in cols.items()}), SAL=json.dumps(SAL))
