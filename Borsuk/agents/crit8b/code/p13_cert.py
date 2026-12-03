#!/usr/bin/env python3
"""Exact LP certificate for Theorem P13: every orthogonal subspace representation (Y_v)_{v in Z13} of G13 = Cay(Z13, +-{1,5})
in R^D has  sum_v dim Y_v <= LAMBDA * D.  Builds the Aut-symmetric polymatroid LP (orbit variables x_O = r(S), S in O),
solves it in floating point, then re-solves the dual EXACTLY over Q on the support of the floating dual and writes a
certificate: multipliers mu_k >= 0 on elemental Shannon rows (k indexes a representative instance (S, i, j) or (i)),
nu_j on additivity rows, pi_O >= 0 on x_O >= 0, with the exact identity
     LAMBDA * x_V - n * x_single = sum_k mu_k s_k(x) + sum_j nu_j e_j(x) + sum_O pi_O x_O     (as linear forms in x).
Usage: p13_cert.py OUT.json"""
import sys, json, itertools, time
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog
OUT = sys.argv[1]
n = 13; SS = {1, 5, 8, 12}; NV = 1 << n; FULL = NV - 1
G = [(a, b) for a in (1, 5, 8, 12) for b in range(n)]
perm = [[(a * x + b) % n for x in range(n)] for a, b in G]
def img(m, p):
    o = 0
    for x in range(n):
        if m >> x & 1: o |= 1 << p[x]
    return o
canon = [min(img(m, p) for p in perm) for m in range(NV)]
reps = sorted(set(canon)); idx = {r_: k for k, r_ in enumerate(reps)}; nvar = len(reps)
oid = [idx[c] for c in canon]
def row(coefs):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = oid[m]; d[k] = d.get(k, 0) + v
    return tuple(sorted((k, v) for k, v in d.items() if v != 0))
ub = {}; 
for Sm in range(NV):
    out_ = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out_, 2):
        key = row([(Sm | 1 << i, 1), (Sm | 1 << j, 1), (Sm | 1 << i | 1 << j, -1), (Sm, -1)])   # s(x) >= 0 (submodular)
        if key and key not in ub: ub[key] = ('sub', Sm, i, j)
for i in range(n):
    key = row([(FULL, 1), (FULL ^ 1 << i, -1)])                                                 # monotone, >= 0
    if key and key not in ub: ub[key] = ('mono', i)
eq = {}
nb = [[j for j in range(n) if (j - i) % n in SS] for i in range(n)]
for v in range(n):
    for k in range(1, 5):
        for T in itertools.combinations(nb[v], k):
            Tm = sum(1 << t for t in T)
            key = row([(Tm | 1 << v, 1), (Tm, -1), (1 << v, -1)])
            if key and key not in eq: eq[key] = ('star', v, list(T))
for v in range(n):
    AC = 1 << v | 1 << ((v + 6) % n); BD = 1 << ((v + 1) % n) | 1 << ((v + 5) % n)
    key = row([(AC | BD, 1), (AC, -1), (BD, -1)])
    if key and key not in eq: eq[key] = ('square', v)
UB = list(ub.items()); EQ = list(eq.items())
single = oid[1]; full = oid[FULL]
# primal: max n x_single s.t. s_k(x) >= 0, e_j(x) = 0, x_V <= 1, x >= 0
Aub = np.zeros((len(UB) + 1, nvar)); bub = np.zeros(len(UB) + 1)
for r_, (key, _) in enumerate(UB):
    for k, v in key: Aub[r_, k] = -v
Aub[-1, full] = 1; bub[-1] = 1
Aeq = np.zeros((len(EQ), nvar))
for r_, (key, _) in enumerate(EQ):
    for k, v in key: Aeq[r_, k] = v
c = np.zeros(nvar); c[single] = -n
res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=np.zeros(len(EQ)), bounds=[(0, None)] * nvar, method='highs')
lam_f = -res.fun
yd = -res.ineqlin.marginals          # >= 0 for <= rows in a max problem (scipy reports for min)
zd = -res.eqlin.marginals
pd = res.lower.marginals
supp_ub = [r_ for r_ in range(len(UB)) if yd[r_] > 1e-9]
supp_eq = [r_ for r_ in range(len(EQ)) if abs(zd[r_]) > 1e-9]
supp_lb = [k for k in range(nvar) if pd[k] > 1e-9]
# exact solve: unknowns mu (supp_ub), nu (supp_eq), pi (supp_lb), LAMBDA; identity in each coordinate k:
#   LAMBDA*[k==full] - n*[k==single] = sum mu s_k + sum nu e_k + pi_k
unk = [('mu', r_) for r_ in supp_ub] + [('nu', r_) for r_ in supp_eq] + [('pi', k) for k in supp_lb] + [('lam', 0)]
M = [[Fraction(0)] * (len(unk) + 1) for _ in range(nvar)]
for col, (t, r_) in enumerate(unk):
    if t == 'mu':
        for k, v in UB[r_][0]: M[k][col] += v
    elif t == 'nu':
        for k, v in EQ[r_][0]: M[k][col] += v
    elif t == 'pi':
        M[r_][col] += 1
    else:
        M[full][col] -= 1
M[single][-1] += -n   # rhs: identity  sum(...) - LAMBDA x_V = -n x_single
# Gaussian elimination, prefer solution close to the float one: solve least-norm by fixing free vars to rounded float values
nu_ = len(unk)
fl = []
for t, r_ in unk:
    fl.append(yd[r_] if t == 'mu' else zd[r_] if t == 'nu' else pd[r_] if t == 'pi' else lam_f)
A = [row_[:] for row_ in M]
piv_cols = []; rr = 0
for col in range(nu_):
    p = next((i for i in range(rr, nvar) if A[i][col] != 0), None)
    if p is None: continue
    A[rr], A[p] = A[p], A[rr]
    pv = A[rr][col]; A[rr] = [x / pv for x in A[rr]]
    for i in range(nvar):
        if i != rr and A[i][col] != 0:
            f = A[i][col]; A[i] = [a - f * b for a, b in zip(A[i], A[rr])]
    piv_cols.append(col); rr += 1
    if rr == nvar: break
consistent = all(A[i][-1] == 0 for i in range(rr, nvar))
free = [col for col in range(nu_) if col not in piv_cols]
sol = [None] * nu_
for col in free: sol[col] = Fraction(fl[col]).limit_denominator(10 ** 6)
for i, col in enumerate(piv_cols):
    sol[col] = A[i][-1] - sum(A[i][f] * sol[f] for f in free)
ok_sign = all(sol[i] >= 0 for i, (t, _) in enumerate(unk) if t in ('mu', 'pi'))
lam = sol[-1]
# full exact re-check of the identity
chk = [Fraction(0)] * nvar
for col, (t, r_) in enumerate(unk):
    if t == 'mu':
        for k, v in UB[r_][0]: chk[k] += sol[col] * v
    elif t == 'nu':
        for k, v in EQ[r_][0]: chk[k] += sol[col] * v
    elif t == 'pi': chk[r_] += sol[col]
target = [Fraction(0)] * nvar; target[full] += lam; target[single] += -n
identity_ok = chk == target
cert = {'theorem': 'sum_v dim Y_v <= LAMBDA * D for orthogonal subspace reps of Cay(Z13, +-{1,5})', 'LAMBDA': str(lam),
        'orbit_reps': reps, 'single_orbit': single, 'full_orbit': full,
        'mu': [[UB[r_][1], [[k, v] for k, v in UB[r_][0]], str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'mu' and sol[col] != 0],
        'nu': [[EQ[r_][1], [[k, v] for k, v in EQ[r_][0]], str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'nu' and sol[col] != 0],
        'pi': [[r_, str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'pi' and sol[col] != 0]}
json.dump(cert, open(OUT, 'w'))
print(json.dumps({'lambda_float': lam_f, 'LAMBDA': str(lam), 'consistent': consistent, 'signs_ok': ok_sign, 'identity_ok': identity_ok,
                  'n_mu': len(cert['mu']), 'n_nu': len(cert['nu']), 'n_pi': len(cert['pi']), 'free': len(free)}))
