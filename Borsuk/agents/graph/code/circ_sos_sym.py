#!/usr/bin/env python3
"""Z_q-symmetric (Fourier-reduced) level-2 SOS dual for a circulant H = Cay(Z_q, ±S), q odd prime, in R^d.
Centred gauge (sum_i x_i = 0); Gram entries G_(i,delta) = <x_i, x_{i+delta}>, delta = 0..k2 (k2 = (q-1)/2).
Certificate (all translation-invariant; orbit sums of representative terms):
  Phi = sum zs(d1,d2,tau) Sum_i S_i + sum za(...) Sum_i A_i + sum_{non-edge orbits f} Sum_i (1 - D_f)(lam_f + <Zf, G>)_i
  Phi + kappa + (1,G)^T W (1,G) - sum_{edge orbits} Sum_i l_e(G)(D_e - 1) - Sum_i mu(G) (G 1)_i == 0
  S = (G_ac G_be + G_ae G_bc)/2 - G_ab G_ce/d, A = (G_ac G_be - G_ae G_bc)/2 for pairs (a,b) = (0, d1), (c,e) = (tau, tau+d2).
PSD via Fourier blocks: ZS, ZA, W block-diagonal in t (Hermitian blocks, t and -t conjugate); Zf real q x q; W >= eta I.
Maximise kappa (kappa > 0: relaxation infeasible, H not a diameter subgraph in R^d).  Saves orbit data for exact rounding.
Usage: circ_sos_sym.py q S(comma) d eta SOLVER OUT.npz   (SOLVER: CLARABEL, SCS, or SCSI = SCS indirect, low memory)"""
import sys, json, time, math, numpy as np, scipy.sparse as sp, cvxpy as cp
t0 = time.time()
q, S, d, eta, SOLVER, OUT = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
k2 = q // 2                      # delta range 0..k2 (even q: delta = q/2 pairs are doubled; identified via the 'nu' multiplier)
kt = (q - 1) // 2                # complex Fourier modes 1..kt; even q adds the real mode q/2
EVEN = (q % 2 == 0)
SS = {s % q for s in S} | {(-s) % q for s in S}
E_orb = [dl for dl in range(1, k2 + 1) if dl in SS]; F_orb = [dl for dl in range(1, k2 + 1) if dl not in SS]
def pair(a, b):
    a %= q; b %= q
    if a == b: return (a, 0)
    dl = (b - a) % q
    return (a, dl) if dl <= k2 else (b, (a - b) % q)
def lin_rep(p): return p[1]
def quad_rep(p1, p2):
    (i1, d1), (i2, d2) = p1, p2
    t1 = (d1, d2, (i2 - i1) % q); t2 = (d2, d1, (i1 - i2) % q)
    return min(t1, t2)
# equation indexing
eq = {('c',): 0}
for dl in range(k2 + 1): eq[('l', dl)] = len(eq)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            r = quad_rep((0, d1), (tau, d2))
            if ('q',) + r not in eq: eq[('q',) + r] = len(eq)
neq = len(eq)
def mono_eq(m):
    # m: tuple of pairs (0, 1 or 2 pairs)
    if len(m) == 0: return eq[('c',)]
    if len(m) == 1: return eq[('l', lin_rep(m[0]))]
    return eq[('q',) + quad_rep(m[0], m[1])]
def STAB(m):
    if len(m) == 0: return q
    if len(m) == 2 and EVEN and m[0][1] == m[1][1] and (m[1][0] - m[0][0]) % q == q // 2: return 2
    return 1
# variable blocks (column offsets)
cols = {}; ncol = 0
def block(name, size):
    global ncol
    cols[name] = (ncol, size); ncol += size
block('kappa', 1)
block('zs', (k2 + 1) ** 2 * q); block('za', k2 * k2 * q); block('w', (k2 + 1) ** 2 * q); block('w0', k2 + 1); block('w00', 1)
for f in F_orb: block(('zf', f), q * q); block(('lam', f), 1)
for e_ in E_orb: block(('l', e_), 1 + (k2 + 1) * q)
block('mu', 1 + (k2 + 1) * q)
if EVEN: block('nu', 1 + (k2 + 1) * q)
zs_idx = lambda d1, d2, tau: cols['zs'][0] + (d1 * (k2 + 1) + d2) * q + tau
za_idx = lambda d1, d2, tau: cols['za'][0] + ((d1 - 1) * k2 + (d2 - 1)) * q + tau
w_idx = lambda d1, d2, tau: cols['w'][0] + (d1 * (k2 + 1) + d2) * q + tau
pidx = lambda p: p[0] * (k2 + 1) + p[1]
R, C, Vv = [], [], []
def add_poly(col, poly, orbit=True):
    # poly: list of (coef, monomial tuple of pairs)
    for c, m in poly:
        R.append(mono_eq(m)); C.append(col); Vv.append(c * (STAB(m) if orbit else 1))
def Dpoly(a, b):
    return [(1.0, (pair(a, a),)), (1.0, (pair(b, b),)), (-2.0, (pair(a, b),))]
add_poly(cols['kappa'][0], [(1.0, ())], orbit=False)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            a, b, c_, e_ = 0, d1, tau, tau + d2
            Spoly = [(0.5, (pair(a, c_), pair(b, e_))), (0.5, (pair(a, e_), pair(b, c_))), (-1.0 / d, (pair(a, b), pair(c_, e_)))]
            add_poly(zs_idx(d1, d2, tau), Spoly)
            if d1 >= 1 and d2 >= 1:
                add_poly(za_idx(d1, d2, tau), [(0.5, (pair(a, c_), pair(b, e_))), (-0.5, (pair(a, e_), pair(b, c_)))])
            add_poly(w_idx(d1, d2, tau), [(1.0, ((0, d1), (tau % q, d2)))])
for dl in range(k2 + 1): add_poly(cols['w0'][0] + dl, [(2.0, ((0, dl),))])
add_poly(cols['w00'][0], [(1.0, ())], orbit=False)
for f in F_orb:
    Df = Dpoly(0, f); base = cols[('zf', f)][0]
    for a in range(q):
        for b in range(q):
            pab = pair(a, b)
            poly = [(1.0, (pab,))] + [(-c, (m[0], pab)) for c, m in Df]
            add_poly(base + a * q + b, poly)
    add_poly(cols[('lam', f)][0], [(1.0, ())] + [(-c, m) for c, m in Df])
for e_ in E_orb:
    De = Dpoly(0, e_); base = cols[('l', e_)][0]
    # - l(G) (D_e - 1), l = c0 + sum_p c_p G_p
    add_poly(base, [(-c, m) for c, m in De] + [(1.0, ())])
    for i in range(q):
        for dl in range(k2 + 1):
            p = (i, dl)
            add_poly(base + 1 + pidx(p), [(-c, (m[0], p)) for c, m in De] + [(1.0, (p,))])
base = cols['mu'][0]
cen = [(1.0, (pair(0, b),)) for b in range(q)]
add_poly(base, [(-c, m) for c, m in cen])
for i in range(q):
    for dl in range(k2 + 1):
        p = (i, dl)
        add_poly(base + 1 + pidx(p), [(-c, (m[0], p)) for c, m in cen])
if EVEN:
    base = cols['nu'][0]; dup = [(1.0, ((0, k2),)), (-1.0, ((k2, k2),))]       # g_0 = G_(0,q/2) - G_(q/2,q/2) (same unordered pair)
    add_poly(base, [(-c, m) for c, m in dup])
    for i in range(q):
        for dl in range(k2 + 1):
            p = (i, dl); add_poly(base + 1 + pidx(p), [(-c, (m[0], p)) for c, m in dup])
Aeq = sp.csr_matrix((Vv, (R, C)), shape=(neq, ncol))
print(json.dumps({'q': q, 'd': d, 'neq': neq, 'ncol': ncol, 'nnz': int(Aeq.nnz), 'sec': round(time.time() - t0, 1)}), flush=True)
x = cp.Variable(ncol)
cons = [Aeq @ x == 0]
th = 2 * np.pi / q
def fourier_blocks(nm, idxf, dims, extra=None):
    """zs(d1,d2,tau) = (1/q)[B0 + 2 sum_t (Re Bt cos + Im Bt sin)]; returns list of block variables (PSD)."""
    n = len(dims)
    B0 = cp.Variable((n + (1 if extra else 0), n + (1 if extra else 0)), symmetric=True)
    Bt = [cp.Variable((n, n), hermitian=True) for _ in range(kt)]
    Bh = cp.Variable((n, n), symmetric=True) if EVEN else None
    cs = []
    off = 1 if extra else 0
    for tau in range(q):
        cosv = np.array([np.cos(th * t * tau) for t in range(1, kt + 1)]); sinv = np.array([np.sin(th * t * tau) for t in range(1, kt + 1)])
        # build matrix expression for all (d1,d2) at this tau
        M = B0[off:, off:] + 2 * sum(cp.real(Bt[t]) * cosv[t] + cp.imag(Bt[t]) * sinv[t] for t in range(kt))
        if EVEN: M = M + Bh * (1.0 if tau % 2 == 0 else -1.0)
        idx = np.array([[idxf(dims[i], dims[j], tau) for j in range(n)] for i in range(n)])
        cs.append(cp.reshape(x[idx.ravel()], (n, n), order='C') == M / q)
    return B0, Bt + ([Bh] if EVEN else []), cs
dS = list(range(k2 + 1)); dA = list(range(1, k2 + 1))
ZS0, ZSt, c1 = fourier_blocks('zs', zs_idx, dS)
ZA0, ZAt, c2 = fourier_blocks('za', za_idx, dA)
W0, Wt, c3 = fourier_blocks('w', w_idx, dS, extra=True)
cons += c1 + c2 + c3
cons += [ZS0 >> 0, ZA0 >> 0] + [B >> 0 for B in ZSt + ZAt]
cons += [W0 >> eta * np.eye(k2 + 2)] + [B >> eta * np.eye(k2 + 1) for B in Wt]
# W constant row: W0[0,0] = w00, W0[0,1+dl] = sqrt(q) w0(dl)
cons += [W0[0, 0] == x[cols['w00'][0]]] + [W0[0, 1 + dl] == math.sqrt(q) * x[cols['w0'][0] + dl] for dl in range(k2 + 1)]
norm = cp.trace(ZS0) + 2 * sum(cp.real(cp.trace(B)) for B in ZSt) + cp.trace(ZA0) + 2 * sum(cp.real(cp.trace(B)) for B in ZAt)
for f in F_orb:
    b0 = cols[('zf', f)][0]
    Zf = cp.reshape(x[b0:b0 + q * q], (q, q), order='C')
    cons += [Zf == Zf.T, Zf >> 0, x[cols[('lam', f)][0]] >= 0]
    norm = norm + cp.trace(Zf) + x[cols[('lam', f)][0]]
cons += [norm == 1]
prob = cp.Problem(cp.Maximize(x[cols['kappa'][0]]), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1)}), flush=True)
if SOLVER == 'SCSI':
    prob.solve(solver='SCS', use_indirect=True, eps_abs=1e-8, eps_rel=1e-8, max_iters=500000, verbose=False)
elif SOLVER == 'SCS':
    prob.solve(solver='SCS', eps_abs=1e-8, eps_rel=1e-8, max_iters=500000, verbose=False)
else:
    prob.solve(solver=SOLVER, verbose=False)
kap = x.value[cols['kappa'][0]] if x.value is not None else None
print(json.dumps({'status': prob.status, 'kappa': kap, 'sec': round(time.time() - t0, 1)}), flush=True)
if x.value is not None:
    np.savez_compressed(OUT, x=x.value, q=q, S=np.array(S), d=d, cols=json.dumps({str(k): v for k, v in cols.items()}))
