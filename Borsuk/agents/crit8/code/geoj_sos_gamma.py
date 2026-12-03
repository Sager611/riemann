#!/usr/bin/env python3
"""[crit8 JUNG variant: origin = circumcentre, |x_u|^2 <= RJ = d/(2(d+1)) for all u (Jung), no centring multiplier;
localiser (RJ - G_00)(lamr + <Zr, G>) >= 0.  Usage: geoj_sos_gamma.py q S d eta SOLVER OUT.npz]
Gamma-reduced level-2 SOS dual for Paley-type circulants H = Cay(Z_q, QR-invariant S) in R^d, Gamma = Z_q x| <g>
(translations and multiplication by g, a generator of the group of quadratic residues; S must be g-invariant).
Same certificate shape and variable layout as circ_sos_sym.py (Z_q orbit data); variables are identified along the orbits of
x -> g x and of the transpose (with orientation signs for the bivector block), equations are kept once per orbit, and PSD
is imposed only on the Fourier blocks t = 0, 1, n0 (n0 a non-residue) — the blocks t in g^k * {1, n0} are unitarily
equivalent.  Output x is expanded to the full Z_q layout, so circ_sos_cert.py / circ_sos_verify.py apply unchanged.
Usage: circ_sos_gamma.py q S(comma) d eta SOLVER OUT.npz [SA]   (SA: add lam2 (1 - D_f)(1 - D_g) >= 0 for pairs of non-edges)"""
import sys, json, time, math, numpy as np, scipy.sparse as sp, cvxpy as cp
t0 = time.time()
q, S, d, eta, SOLVER, OUT = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
SA = len(sys.argv) > 7 and sys.argv[7] == 'SA'          # add Sherali-Adams products lam2 (1 - D_f)(1 - D_g) >= 0 over pairs of non-edges
k2 = (q - 1) // 2
SS = {s % q for s in S} | {(-s) % q for s in S}
QR = sorted({(x * x) % q for x in range(1, q)})
r0 = next(r for r in range(2, q) if len({pow(r, e, q) for e in range(1, q)}) == q - 1); g = (r0 * r0) % q
assert {(g * s) % q for s in SS} == SS, 'S must be invariant under multiplication by g'
n0 = next(t for t in range(1, q) if t not in QR)
E_orb = [dl for dl in range(1, k2 + 1) if dl in SS]; F_orb = [dl for dl in range(1, k2 + 1) if dl not in SS]
def pair(a, b):
    a %= q; b %= q
    if a == b: return (a, 0)
    dl = (b - a) % q
    return (a, dl) if dl <= k2 else (b, (a - b) % q)
def oriented(a, b):
    a %= q; b %= q; dl = (b - a) % q
    return ((a, dl), 1) if dl <= k2 else ((b, (a - b) % q), -1)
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
neq = len(eq); eqkeys = list(eq)
def mono_eq(m):
    if len(m) == 0: return eq[('c',)]
    if len(m) == 1: return eq[('l', m[0][1])]
    return eq[('q',) + quad_rep(m[0], m[1])]
STAB = lambda m: q if len(m) == 0 else 1
cols = {}; ncol = 0
def block(name, size):
    global ncol
    cols[name] = (ncol, size); ncol += size
block('kappa', 1)
block('zs', (k2 + 1) ** 2 * q); block('za', k2 * k2 * q); block('w', (k2 + 1) ** 2 * q); block('w0', k2 + 1); block('w00', 1)
for f in F_orb: block(('zf', f), q * q); block(('lam', f), 1)
for e_ in E_orb: block(('l', e_), 1 + (k2 + 1) * q)
block('zr', q * q); block('lamr', 1)
RJ = d / (2.0 * (d + 1))
if SA: block('lam2', len(F_orb) * len(F_orb) * q)
lam2_idx = lambda f, g_, tau: cols['lam2'][0] + (F_orb.index(f) * len(F_orb) + F_orb.index(g_)) * q + tau
zs_idx = lambda d1, d2, tau: cols['zs'][0] + (d1 * (k2 + 1) + d2) * q + tau
za_idx = lambda d1, d2, tau: cols['za'][0] + ((d1 - 1) * k2 + (d2 - 1)) * q + tau
w_idx = lambda d1, d2, tau: cols['w'][0] + (d1 * (k2 + 1) + d2) * q + tau
pidx = lambda p: p[0] * (k2 + 1) + p[1]
R, C, Vv = [], [], []
def add_poly(col, poly, orbit=True):
    for c, m in poly:
        R.append(mono_eq(m)); C.append(col); Vv.append(c * (STAB(m) if orbit else 1))
def Dpoly(a, b): return [(1.0, (pair(a, a),)), (1.0, (pair(b, b),)), (-2.0, (pair(a, b),))]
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
for f in F_orb:
    Df = Dpoly(0, f); base = cols[('zf', f)][0]
    for a in range(q):
        for b in range(q):
            pab = pair(a, b); add_poly(base + a * q + b, [(1.0, (pab,))] + [(-c, (m[0], pab)) for c, m in Df])
    add_poly(cols[('lam', f)][0], [(1.0, ())] + [(-c, m) for c, m in Df])
for e_ in E_orb:
    De = Dpoly(0, e_); base = cols[('l', e_)][0]
    add_poly(base, [(-c, m) for c, m in De] + [(1.0, ())])
    for i in range(q):
        for dl in range(k2 + 1):
            p = (i, dl); add_poly(base + 1 + pidx(p), [(-c, (m[0], p)) for c, m in De] + [(1.0, (p,))])
base = cols['zr'][0]
for a in range(q):
    for b in range(q):
        pab = pair(a, b); add_poly(base + a * q + b, [(RJ, (pab,)), (-1.0, ((0, 0), pab))])
add_poly(cols['lamr'][0], [(RJ, ()), (-1.0, ((0, 0),))])
if SA:
    for f in F_orb:
        for g_ in F_orb:
            for tau in range(q):
                Df = [(1.0, ())] + [(-c, m) for c, m in Dpoly(0, f)]; Dg = [(1.0, ())] + [(-c, m) for c, m in Dpoly(tau, tau + g_)]
                prod = [(ca * cb, ma + mb) for ca, ma in Df for cb, mb in Dg]
                add_poly(lam2_idx(f, g_, tau), prod)
Aeq = sp.csr_matrix((Vv, (R, C)), shape=(neq, ncol))
print(json.dumps({'q': q, 'd': d, 'g': g, 'n0': n0, 'neq': neq, 'ncol': ncol, 'sec': round(time.time() - t0, 1)}), flush=True)
# ---- symmetry maps on variables: list of (src, dst, sign)
def var_maps(u):
    out = []
    for d1 in range(k2 + 1):
        for d2 in range(k2 + 1):
            for tau in range(q):
                (i1, e1) = pair(0, u * d1); (i2, e2) = pair(u * tau - i1, u * (tau + d2) - i1)
                out.append((zs_idx(d1, d2, tau), zs_idx(e1, e2, i2), 1)); out.append((w_idx(d1, d2, tau), w_idx(e1, e2, i2), 1))
                if d1 >= 1 and d2 >= 1:
                    (c1, s1) = oriented(0, u * d1); i1 = c1[0]; (c2, s2) = oriented(u * tau - i1, u * (tau + d2) - i1)
                    out.append((za_idx(d1, d2, tau), za_idx(c1[1], c2[1], c2[0]), s1 * s2))
    for dl in range(k2 + 1): out.append((cols['w0'][0] + dl, cols['w0'][0] + pair(0, u * dl)[1], 1))
    for f in F_orb:
        (s_, f2) = pair(0, u * f); b1, b2 = cols[('zf', f)][0], cols[('zf', f2)][0]
        for a in range(q):
            for b in range(q): out.append((b1 + a * q + b, b2 + ((u * a - s_) % q) * q + (u * b - s_) % q, 1))
        out.append((cols[('lam', f)][0], cols[('lam', f2)][0], 1))
    for e_ in E_orb:
        (s_, e2) = pair(0, u * e_); b1, b2 = cols[('l', e_)][0], cols[('l', e2)][0]
        out.append((b1, b2, 1))
        for j in range(q):
            for dl in range(k2 + 1): out.append((b1 + 1 + pidx((j, dl)), b2 + 1 + pidx(pair(u * j - s_, u * j + u * dl - s_)), 1))
    if SA:
        for f in F_orb:
            for g_ in F_orb:
                for tau in range(q):
                    (s_, f2) = pair(0, u * f); (t2, g2) = pair(u * tau - s_, u * (tau + g_) - s_)
                    out.append((lam2_idx(f, g_, tau), lam2_idx(f2, g2, t2), 1))
    b1 = cols['zr'][0]
    for a in range(q):
        for b in range(q): out.append((b1 + a * q + b, b1 + ((u * a) % q) * q + (u * b) % q, 1))
    out.append((cols['lamr'][0], cols['lamr'][0], 1))
    return out
def transpose_maps():
    out = []
    for d1 in range(k2 + 1):
        for d2 in range(k2 + 1):
            for tau in range(q):
                out.append((zs_idx(d1, d2, tau), zs_idx(d2, d1, (-tau) % q), 1)); out.append((w_idx(d1, d2, tau), w_idx(d2, d1, (-tau) % q), 1))
                if d1 >= 1 and d2 >= 1: out.append((za_idx(d1, d2, tau), za_idx(d2, d1, (-tau) % q), 1))
    for f in F_orb:
        b1 = cols[('zf', f)][0]
        for a in range(q):
            for b in range(q): out.append((b1 + a * q + b, b1 + b * q + a, 1))
    b1 = cols['zr'][0]
    for a in range(q):
        for b in range(q): out.append((b1 + a * q + b, b1 + b * q + a, 1))
    if SA:
        for f in F_orb:
            for g_ in F_orb:
                for tau in range(q):
                    (t2, f2) = pair(-tau, -tau + f)
                    out.append((lam2_idx(f, g_, tau), lam2_idx(g_, f2, t2), 1))
    return out
parent = list(range(ncol)); par = [0] * ncol            # parity to parent (0: +, 1: -)
def find(x):
    path = []
    while parent[x] != x: path.append(x); x = parent[x]
    root = x; acc = 0
    for y in reversed(path):
        acc ^= par[y]; par[y] = acc; parent[y] = root
    return root
def parity(x):
    find(x); return par[x] if parent[x] != x else 0
zero = set()
def union(a, b, s):
    ra, rb = find(a), find(b); pa, pb = parity(a), parity(b)
    want = 0 if s == 1 else 1
    if ra == rb:
        if (pa ^ pb) != want: zero.add(ra)
        return
    parent[rb] = ra; par[rb] = pa ^ pb ^ want
for (a, b, s) in var_maps(g) + transpose_maps(): union(a, b, s)
roots = {}; P_rows, P_cols, P_vals = [], [], []
zr = {find(z_) for z_ in zero}
for v in range(ncol):
    r_ = find(v)
    if r_ in zr: continue
    if r_ not in roots: roots[r_] = len(roots)
    P_rows.append(v); P_cols.append(roots[r_]); P_vals.append(-1.0 if parity(v) else 1.0)
nz = len(roots)
P = sp.csr_matrix((P_vals, (P_rows, P_cols)), shape=(ncol, nz))
# equation orbits under g
def eq_map(k, u):
    if k[0] == 'c': return k
    if k[0] == 'l': return ('l', pair(0, u * k[1])[1])
    _, d1, d2, tau = k
    p1 = pair(0, u * d1); p2 = pair(u * tau, u * (tau + d2))
    return ('q',) + quad_rep(p1, p2)
seen = set(); rep_rows = []
for k in eqkeys:
    if k in seen: continue
    orb = [k]; seen.add(k); cur = k
    while True:
        cur = eq_map(cur, g)
        if cur in seen: break
        seen.add(cur); orb.append(cur)
    rep_rows.append(eq[k])
AP = (Aeq[rep_rows] @ P).tocsr()
print(json.dumps({'nz': nz, 'forced_zero_orbits': len(zr), 'eq_orbits': len(rep_rows), 'sec': round(time.time() - t0, 1)}), flush=True)
z = cp.Variable(nz)
xP = P @ z
cons = [AP @ z == 0]
th = 2 * np.pi / q
def dft_block(idxf, dset, t):
    n = len(dset)
    Rm = np.zeros((n * n, ncol)); Im = np.zeros((n * n, ncol))
    rows_r, cols_r, vr, vi = [], [], [], []
    for i, a in enumerate(dset):
        for j, b in enumerate(dset):
            for tau in range(q):
                rows_r.append(i * n + j); cols_r.append(idxf(a, b, tau)); vr.append(math.cos(th * t * tau)); vi.append(math.sin(th * t * tau))
    Mr = sp.csr_matrix((vr, (rows_r, cols_r)), shape=(n * n, ncol)) @ P; Mi = sp.csr_matrix((vi, (rows_r, cols_r)), shape=(n * n, ncol)) @ P
    return cp.reshape(Mr @ z, (n, n), order='C'), cp.reshape(Mi @ z, (n, n), order='C')
def psd_herm(Re, Im, n, margin=0.0):
    Big = cp.bmat([[Re, -Im], [Im, Re]])
    return [(Big + Big.T) / 2 >> margin * np.eye(2 * n)]
dS = list(range(k2 + 1)); dA = list(range(1, k2 + 1))
norm = 0
for idxf, dset, nm in ((zs_idx, dS, 'S'), (za_idx, dA, 'A')):
    n = len(dset)
    for t in (0, 1, n0):
        Re, Im = dft_block(idxf, dset, t)
        if t == 0: cons.append((Re + Re.T) / 2 >> 0)
        else: cons += psd_herm(Re, Im, n)
        norm = norm + cp.trace(Re)
# W blocks (t = 0 with the constant row)
Re0, _ = dft_block(w_idx, dS, 0)
w00 = xP[cols['w00'][0]]; w0 = cp.hstack([xP[cols['w0'][0] + dl] for dl in dS])
B0 = cp.bmat([[cp.reshape(w00, (1, 1)), math.sqrt(q) * cp.reshape(w0, (1, k2 + 1))], [math.sqrt(q) * cp.reshape(w0, (k2 + 1, 1)), Re0]])
cons.append((B0 + B0.T) / 2 >> eta * np.eye(k2 + 2))
for t in (1, n0):
    Re, Im = dft_block(w_idx, dS, t); cons += psd_herm(Re, Im, k2 + 1, eta)
f0 = F_orb[0]
b0 = cols[('zf', f0)][0]
Zf = cp.reshape(xP[b0:b0 + q * q], (q, q), order='C')
cons += [(Zf + Zf.T) / 2 >> 0] + [xP[cols[('lam', f)][0]] >= 0 for f in F_orb]
if SA:
    b2, n2 = cols['lam2']; cons.append(xP[b2:b2 + n2] >= 0)
norm = norm + cp.trace(Zf) + xP[cols[('lam', f0)][0]]
b0r = cols['zr'][0]
Zr = cp.reshape(xP[b0r:b0r + q * q], (q, q), order='C')
cons += [(Zr + Zr.T) / 2 >> 0, xP[cols['lamr'][0]] >= 0]
norm = norm + cp.trace(Zr) + xP[cols['lamr'][0]]
cons.append(norm == 1)
prob = cp.Problem(cp.Maximize(xP[cols['kappa'][0]]), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1)}), flush=True)
if SOLVER == 'SCS':
    prob.solve(solver='SCS', eps_abs=1e-9, eps_rel=1e-9, max_iters=1000000, verbose=False)
elif SOLVER == 'CLARABEL2':
    prob.solve(solver='CLARABEL', max_iter=1000, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, static_regularization_constant=1e-7, verbose=False)
else:
    prob.solve(solver=SOLVER, verbose=False)
xv = P @ z.value if z.value is not None else None
kap = float(xv[cols['kappa'][0]]) if xv is not None else None
resid = float(np.abs(Aeq @ xv).max()) if xv is not None else None
print(json.dumps({'status': prob.status, 'kappa': kap, 'max_eq_residual_all_rows': resid, 'sec': round(time.time() - t0, 1)}), flush=True)
if xv is not None:
    np.savez_compressed(OUT, x=xv, q=q, S=np.array(S), d=d, sa=int(SA), cols=json.dumps({str(k): v for k, v in cols.items()}))
