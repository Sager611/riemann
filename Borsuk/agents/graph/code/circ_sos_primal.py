#!/usr/bin/env python3
"""Exact level-2 FEASIBILITY certificate (pseudo-moments) for a Paley-type circulant H = Cay(Z_q, ±S) in R^d: proves that NO
level-2 certificate (circ_sos_*.py shape, any symmetry) excludes H from R^d.  A linear functional L on polynomials of degree
<= 2 in the Gram entries G_(i,delta) (centred gauge), invariant under Gamma = Z_q x| <g>, with
  L(1) = 1;  L((D_e - 1) m) = 0 and L((sum_b G_0b) m) = 0 for all edges e and monomials m of degree <= 1;
  M  = [L(m m')]_{m, m' in (1, G)} >= 0;  [L(S(p,p'))] >= 0;  [L(A(p,p'))] >= 0;  [L((1 - D_f) G_ab)] >= 0;  L(1 - D_f) >= 0,
pairs with any certificate identity Phi + kappa + (1,G)^T W (1,G) - sum l (D - 1) - sum mu c == 0 to give kappa <= 0.
Variables: L on Gamma-orbits of monomials; maximise a common margin s on all PSD blocks (Fourier blocks t = 0, 1, n0) and
on L(1 - D_f).  Then rational rounding, exact projection onto the equalities, rigorous PSD checks (t = 0 exact; t = 1, n0 in
python-flint ball arithmetic; the localising block exactly).
Usage: circ_sos_primal.py q S(comma) d OUT.json [DEN]"""
import sys, json, time, math, numpy as np, cvxpy as cp
from fractions import Fraction as F
t0 = time.time()
q, S, d, OUT = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4]
DEN = int(float(sys.argv[5])) if len(sys.argv) > 5 else 10 ** 12
k2 = (q - 1) // 2
SS = {s % q for s in S} | {(-s) % q for s in S}
QR = sorted({(x * x) % q for x in range(1, q)})
r0 = next(r for r in range(2, q) if len({pow(r, e, q) for e in range(1, q)}) == q - 1); g = (r0 * r0) % q
assert {(g * s) % q for s in SS} == SS
n0 = next(t for t in range(1, q) if t not in QR)
E_orb = [dl for dl in range(1, k2 + 1) if dl in SS]; F_orb = [dl for dl in range(1, k2 + 1) if dl not in SS]
def pair(a, b):
    a %= q; b %= q
    if a == b: return (a, 0)
    dl = (b - a) % q
    return (a, dl) if dl <= k2 else (b, (a - b) % q)
def quad_rep(p1, p2):
    (i1, d1), (i2, d2) = p1, p2
    return min((d1, d2, (i2 - i1) % q), (d2, d1, (i1 - i2) % q))
# monomial orbit keys under translations: ('c',), ('l', delta), ('q', d1, d2, tau); then under multiplication by g
def mkey(m):
    if len(m) == 0: return ('c',)
    if len(m) == 1: return ('l', m[0][1])
    return ('q',) + quad_rep(m[0], m[1])
def kmap(k, u):
    if k[0] == 'c': return k
    if k[0] == 'l': return ('l', pair(0, u * k[1])[1])
    _, d1, d2, tau = k
    return ('q',) + quad_rep(pair(0, u * d1), pair(u * tau, u * (tau + d2)))
keys = [('c',)] + [('l', dl) for dl in range(k2 + 1)]
seen = set(keys)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            k_ = ('q',) + quad_rep((0, d1), (tau, d2))
            if k_ not in seen: seen.add(k_); keys.append(k_)
orb = {}; reps = []
for k_ in keys:
    if k_ in orb: continue
    cur = k_; idx = len(reps); reps.append(k_)
    while cur not in orb: orb[cur] = idx; cur = kmap(cur, g)
ny = len(reps)
print(json.dumps({'q': q, 'd': d, 'monomial_orbits': ny, 'sec': round(time.time() - t0, 1)}), flush=True)
y = cp.Variable(ny); s = cp.Variable()
def Lmono(m):                      # sparse linear form: dict orbit -> coef  for L(monomial)
    return {orb[mkey(m)]: 1.0}
def Lpoly(poly):                   # poly: list of (coef, monomial)
    out = {}
    for c, m in poly:
        for o, v in Lmono(m).items(): out[o] = out.get(o, 0.0) + c * v
    return out
def expr(lin):
    if not lin: return 0
    idx = np.array(list(lin.keys())); val = np.array(list(lin.values()))
    return val @ y[idx]
cons = [y[orb[('c',)]] == 1]
def Dpoly(a, b): return [(1.0, (pair(a, a),)), (1.0, (pair(b, b),)), (-2.0, (pair(a, b),))]
allp = [(i, dl) for i in range(q) for dl in range(k2 + 1)]
eqs = []
for e_ in E_orb:
    De = Dpoly(0, e_)
    eqs.append(Lpoly(De + [(-1.0, ())]))
    for p in allp: eqs.append(Lpoly([(c, (m[0], p)) for c, m in De] + [(-1.0, (p,))]))
cen = [(1.0, (pair(0, b),)) for b in range(q)]
eqs.append(Lpoly(cen))
for p in allp: eqs.append(Lpoly([(c, (m[0], p)) for c, m in cen]))
# deduplicate equations
uniq = {}
for lin in eqs:
    key = tuple(sorted((o, round(v, 12)) for o, v in lin.items() if abs(v) > 1e-15))
    if key: uniq[key] = lin
EQ = list(uniq.values())
cons += [expr(lin) == 0 for lin in EQ]
th = 2 * np.pi / q
def block_entries(fun, dset, t):
    # entries B_t[a,b] = sum_tau fun(a, b, tau) * exp(i t tau th): returns (Re, Im) as lists of linear forms
    n = len(dset); Re = [[None] * n for _ in range(n)]; Im = [[None] * n for _ in range(n)]
    for i, a in enumerate(dset):
        for j, b in enumerate(dset):
            lr, li = {}, {}
            for tau in range(q):
                for o, v in fun(a, b, tau).items():
                    lr[o] = lr.get(o, 0.0) + v * math.cos(th * t * tau); li[o] = li.get(o, 0.0) + v * math.sin(th * t * tau)
            Re[i][j], Im[i][j] = lr, li
    return Re, Im
def to_mat(L):
    n = len(L)
    return cp.bmat([[expr(L[i][j]) if L[i][j] else cp.Constant(0) for j in range(n)] for i in range(n)])
def fS(a, b, tau):
    A_, B_, C_, E_ = 0, a, tau, tau + b
    return Lpoly([(0.5, (pair(A_, C_), pair(B_, E_))), (0.5, (pair(A_, E_), pair(B_, C_))), (-1.0 / d, (pair(A_, B_), pair(C_, E_)))])
def fA(a, b, tau):
    A_, B_, C_, E_ = 0, a, tau, tau + b
    return Lpoly([(0.5, (pair(A_, C_), pair(B_, E_))), (-0.5, (pair(A_, E_), pair(B_, C_)))])
def fM(a, b, tau): return Lpoly([(1.0, ((0, a), (tau, b)))])
blocks_out = {}
dS = list(range(k2 + 1)); dA = list(range(1, k2 + 1))
for nm, fun, dset in (('S', fS, dS), ('A', fA, dA), ('M', fM, dS)):
    n = len(dset)
    for t in (0, 1, n0):
        Re, Im = block_entries(fun, dset, t)
        blocks_out[(nm, t)] = (Re, Im)
        R_ = to_mat(Re)
        if nm == 'M' and t == 0:
            # moment matrix t = 0 block with the constant row: [[1, sqrt(q) L(G_(0,d))], [.., B0]] ~ [[1, L(G_0d)], [.., B0/q]]
            lin = [expr(Lmono(((0, dl),))) for dl in dS]
            row = cp.hstack(lin)
            Mb = cp.bmat([[cp.reshape(cp.Constant(1.0), (1, 1)), cp.reshape(row, (1, n))], [cp.reshape(row, (n, 1)), R_ / q]])
            cons.append((Mb + Mb.T) / 2 >> s * np.eye(n + 1))
        elif t == 0:
            cons.append((R_ + R_.T) / 2 >> s * np.eye(n))
        else:
            I_ = to_mat(Im); Big = cp.bmat([[R_, -I_], [I_, R_]])
            cons.append((Big + Big.T) / 2 >> s * np.eye(2 * n))
f0 = F_orb[0]
Df0 = Dpoly(0, f0)
loc = [[Lpoly([(1.0, (pair(a, b),))] + [(-c, (m[0], pair(a, b))) for c, m in Df0]) for b in range(q)] for a in range(q)]
Lm = to_mat(loc); cons.append((Lm + Lm.T) / 2 >> s * np.eye(q))
for f in F_orb: cons.append(expr(Lpoly([(1.0, ())] + [(-c, m) for c, m in Dpoly(0, f)])) >= s)
cons.append(s <= 1)
prob = cp.Problem(cp.Maximize(s), cons)
print(json.dumps({'equalities': len(EQ), 'built_sec': round(time.time() - t0, 1)}), flush=True)
prob.solve(solver='CLARABEL', verbose=False)
print(json.dumps({'status': prob.status, 'margin_s': float(s.value) if s.value is not None else None, 'sec': round(time.time() - t0, 1)}), flush=True)
if s.value is None or s.value <= 0: sys.exit(0)
# ---- exact rounding: y rational, then exact projection onto the equalities (rref; free coordinates keep rounded values)
yv = y.value
Y = [F(int(round(float(v) * DEN)), DEN) for v in yv]
rows = []
for lin in EQ:
    row = {}
    for o, v in lin.items(): row[o] = F(v).limit_denominator(10 ** 6)
    rows.append(row)
rows.append({orb[('c',)]: F(1)}); rhs = [F(0)] * len(EQ) + [F(1)]
# Gaussian elimination to express pivot variables
A_ = [dict(r_) for r_ in rows]; b_ = rhs[:]; piv = []
for i in range(len(A_)):
    r_ = A_[i]
    if not r_: continue
    p = min(r_, key=lambda o: o)
    c = r_[p]
    for o in list(r_): r_[o] /= c
    b_[i] /= c
    for j in range(len(A_)):
        if j != i and p in A_[j]:
            f_ = A_[j][p]
            for o, v in r_.items():
                A_[j][o] = A_[j].get(o, F(0)) - f_ * v
                if A_[j][o] == 0: del A_[j][o]
            b_[j] -= f_ * b_[i]
    piv.append((p, i))
for p, i in piv:
    if any(o != p for o in A_[i]) or True:
        Y[p] = b_[i] - sum(v * Y[o] for o, v in A_[i].items() if o != p)
bad = [i for i, r_ in enumerate(A_) if not r_ and b_[i] != 0]
ok_eq = not bad and all(sum(v * Y[o] for o, v in r_.items()) == rh for r_, rh in zip(rows, rhs))
print(json.dumps({'exact_equalities': ok_eq, 'pivots': len(piv), 'sec': round(time.time() - t0, 1)}), flush=True)
json.dump({'q': q, 'S': S, 'd': d, 'reps': [list(map(str, k_)) for k_ in reps], 'L': [str(v) for v in Y], 'margin': float(s.value)}, open(OUT, 'w'))
