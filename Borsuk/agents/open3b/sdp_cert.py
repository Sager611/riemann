r"""sdp_cert.py - EXACTLY VERIFIED exclusion of an abstract patch pattern at r = 1/3 via the rank-relaxed SDP (outer-body relaxation).
Pattern: n points x_i = (u_i, b_i) with prescribed closed W-Voronoi cells, |b_i|^2 >= B2, required edges |x_i - x_j|^2 >= T2 + t, all
pairs |x_i - x_j|^2 <= 1 - t, ball |x_i|^2 <= 1/3, unit balls |x_i - p_k|^2 <= 1.  Variables: GW = Gram of (p_0, p_1, p_2, u_1..u_n)
(contact block fixed, PSD, any rank), GB = Gram of (b_1..b_n) (PSD, any rank), t.  Every admissible realisation gives a feasible point
with t >= 0; so a certified bound t <= D < 0 excludes the pattern from every admissible set.
Certificate: CLARABEL dual -> rational multipliers y >= 0 (inequalities), lam (equalities); Z_W, Z_B forced exactly by stationarity;
mu = smallest rational shift with Z + mu I PSD (exact LDL^T in Fractions); bound t <= D + mu_W tr(GW)max + mu_B tr(GB)max + |r_t| t_max.
Contacts in exact form: p_k = (sqrt(1/3) cos, sqrt(1/3) sin) has irrational coordinates, but only their Gram (1/3 on the diagonal,
-1/6 off) enters, which is rational.
Usage: sdp_cert.py B2 T2 'cell,cell,...' 'i-j,i-j,...'"""
import sys, itertools
from fractions import Fraction as F
import numpy as np, cvxpy as cp
B2, T2 = F(sys.argv[1]), F(sys.argv[2]); cells = [int(c) for c in sys.argv[3].split(',')]
E = set(tuple(sorted(int(a) for a in e.split('-'))) for e in sys.argv[4].split(',')); n = len(cells); m = 3 + n
CG = [[F(1, 3) if a == b else F(-1, 6) for b in range(3)] for a in range(3)]          # contact Gram (exact)
# ---- linear forms: dict var -> coeff ; var = ('W', a, b) a<=b, ('B', a, b) a<=b, 't' ----
def W(a, b): return ('W', min(a, b), max(a, b))
def Bv(a, b): return ('B', min(a, b), max(a, b))
def add(d, k, c): d[k] = d.get(k, 0) + c
def du2(i, j): d = {}; add(d, W(3 + i, 3 + i), 1); add(d, W(3 + j, 3 + j), 1); add(d, W(3 + i, 3 + j), -2); return d
def dup(i, k): d = {}; add(d, W(3 + i, 3 + i), 1); add(d, W(k, k), 1); add(d, W(3 + i, k), -2); return d
def db2(i, j): d = {}; add(d, Bv(i, i), 1); add(d, Bv(j, j), 1); add(d, Bv(i, j), -2); return d
def comb(*parts):
    d = {}
    for s, p in parts:
        for k, c in p.items(): add(d, k, s * c)
    return d
ineq = []   # (form, const): form + const <= 0
labels = []
eq = []     # (form, const): form + const == 0
for a in range(3):
    for b in range(a, 3): eq.append(({W(a, b): 1}, -CG[a][b]))
for i in range(n):
    ineq.append((comb((1, {W(3 + i, 3 + i): 1}), (1, {Bv(i, i): 1})), -F(1, 3))); labels.append(('ball', i))
    ineq.append(({Bv(i, i): -1}, B2)); labels.append(('|b|>=beta', i))
    for k in range(3): ineq.append((comb((1, dup(i, k)), (1, {Bv(i, i): 1})), F(-1))); labels.append(('unit ball p%d' % k, i))
    c = cells[i]
    for k in range(3):
        if k != c: ineq.append((comb((1, dup(i, c)), (-1, dup(i, k))), F(0))); labels.append(('cell %d vs %d' % (c, k), i))
for i, j in itertools.combinations(range(n), 2):
    d = comb((1, du2(i, j)), (1, db2(i, j)))
    ineq.append((comb((1, d), (1, {'t': 1})), F(-1))); labels.append(('diam<=1', (i, j)))                     # d + t - 1 <= 0
    if (i, j) in E: ineq.append((comb((-1, d), (1, {'t': 1})), T2)); labels.append(('edge>=T', (i, j)))        # -d + t + T2 <= 0
# ---- solve with cvxpy (float) ----
GWv = cp.Variable((m, m), symmetric=True); GBv = cp.Variable((n, n), symmetric=True); tv = cp.Variable()
def expr(form):
    e = 0
    for k, c in form.items():
        if k == 't': e = e + float(c) * tv
        elif k[0] == 'W': e = e + float(c) * GWv[k[1], k[2]]
        else: e = e + float(c) * GBv[k[1], k[2]]
    return e
ci = [expr(f) + float(c) <= 0 for f, c in ineq]; ce = [expr(f) + float(c) == 0 for f, c in eq]
cW = GWv >> 0; cB = GBv >> 0
prob = cp.Problem(cp.Maximize(tv), ci + ce + [cW, cB]); prob.solve(solver=cp.CLARABEL)
print(f'float SDP: status {prob.status}, max t = {prob.value:.6f}', flush=True)
# ---- exact verification ----
def rat(x, den=10 ** 9): return F(round(x * den), den)
y = [max(F(0), rat(float(c.dual_value))) for c in ci]
lam = [rat(float(c.dual_value)) for c in ce]
# Lagrangian L = t - sum y_k (form_k + const_k) - sum lam_e (form_e + const_e) + <Z_W, GW> + <Z_B, GB>; stationarity fixes Z
coef = {}
for yk, (f, c) in zip(y, ineq):
    for k, v in f.items(): add(coef, k, -yk * v)
for le, (f, c) in zip(lam, eq):
    for k, v in f.items(): add(coef, k, -le * v)
rt = 1 + coef.get('t', 0)                                     # residual coefficient of t
ZW = [[F(0)] * m for _ in range(m)]; ZB = [[F(0)] * n for _ in range(n)]
for k, v in coef.items():
    if k == 't': continue
    M = ZW if k[0] == 'W' else ZB; a, b = k[1], k[2]
    if a == b: M[a][a] = -v
    else: M[a][b] = M[b][a] = -v / 2
D = -sum(yk * c for yk, (f, c) in zip(y, ineq)) - sum(le * c for le, (f, c) in zip(lam, eq))
def psd_shift(M):
    """smallest mu in a dyadic search with M + mu I PSD (exact LDL^T over Fractions)"""
    k = len(M)
    def ispsd(mu):
        A = [[M[i][j] + (mu if i == j else 0) for j in range(k)] for i in range(k)]
        for p in range(k):
            if A[p][p] < 0: return False
            if A[p][p] == 0:
                if any(A[p][q] != 0 for q in range(p + 1, k)): return False
                continue
            for i in range(p + 1, k):
                f_ = A[i][p] / A[p][p]
                for j in range(p + 1, k): A[i][j] -= f_ * A[p][j]
        return True
    if ispsd(F(0)): return F(0)
    mu = F(1, 10 ** 12)
    while not ispsd(mu): mu *= 2
    return mu
muW, muB = psd_shift(ZW), psd_shift(ZB)
trW = F(3, 3) + F(n, 3); trB = F(n, 3); tmax = (1 - T2) / 2                 # trace bounds: diag entries <= 1/3; t <= (1 - T2)/2
bound = D + muW * trW + muB * trB + abs(rt) * max(tmax, F(1))
print(f'exact: dual value D = {float(D):.6f}, shifts mu_W = {float(muW):.2e}, mu_B = {float(muB):.2e}, |r_t| = {float(abs(rt)):.2e}')
print(f'VERIFIED BOUND: t <= {float(bound):.6f}  ->', 'PATTERN EXCLUDED (certified)' if bound < 0 else 'not certified', flush=True)
import os
if os.environ.get('SHOWDUAL'):
    from collections import defaultdict
    agg = defaultdict(float)
    for yk, lab in zip(y, labels):
        if yk > 0: agg[lab[0].split(' p')[0] if lab[0].startswith('unit') else lab[0]] += float(yk)
    print('dual weight by constraint type:', {k: round(v, 4) for k, v in sorted(agg.items(), key=lambda kv: -kv[1])})
    act = sorted([(float(yk), lab) for yk, lab in zip(y, labels) if yk > 1e-6], reverse=True)[:24]
    print('largest multipliers:', [(round(a, 4), b) for a, b in act])
