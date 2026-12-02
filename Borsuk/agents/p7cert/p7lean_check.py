"""Exact checker for P7 certificates in the plain-text format of LEAN_CERT.md (reference implementation for Lean).
All arithmetic in fractions.Fraction; no floating point.  Usage: p7lean_check.py CERT.txt"""
import sys
from fractions import Fraction as F
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
toks = open(sys.argv[1]).read().split(); pos = 0
def nxt():
    global pos; t = toks[pos]; pos += 1; return t
assert nxt() == 'P7CERT' and nxt() == '1'
assert nxt() == 'R0'; r0 = F(int(nxt()), int(nxt()))
assert nxt() == 'D'; Dn = int(nxt()); De = int(nxt()); D = F(Dn, 2 ** De)
assert nxt() == 'SCALE'; K = int(nxt()); S = F(1, 2 ** K)
assert nxt() == 'T'; T = [[F(int(nxt())) * S for j in range(4)] for i in range(4)]
# H1
assert F(3, 8) < r0 < F(2, 5), 'r0 out of range'
assert D >= (2 - 5 * r0) / (3 * r0 - 1), 'D below dmax'
def Emat(s):
    q = {pr: 1 - s[k] for k, pr in enumerate(PR)}
    q0 = [q[(0, j)] for j in range(1, 5)]
    E = [[F(0)] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            E[a][b] = q0[a] if a == b else (q0[a] + q0[b] - q[(min(a, b) + 1, max(a, b) + 1)]) / 2
    return E
VERT = [[F(0)] * 10] + [[D if k == kk else F(0) for kk in range(10)] for k in range(10)]
EV = [Emat(s) for s in VERT]; EPS = [[E[j][j] for j in range(4)] for E in EV]
# H2: positive definite (all leading principal minors > 0, via exact LDL')
def pd(E):
    L = [[F(0)] * 4 for _ in range(4)]; Dg = [F(0)] * 4
    for j in range(4):
        Dg[j] = E[j][j] - sum(L[j][k] ** 2 * Dg[k] for k in range(j))
        if Dg[j] <= 0: return False
        for i in range(j + 1, 4): L[i][j] = (E[i][j] - sum(L[i][k] * L[j][k] * Dg[k] for k in range(j))) / Dg[j]
    return True
assert all(pd(E) for E in EV), 'vertex Gram not positive definite'
# H3: det T != 0
def det(A):
    A = [row[:] for row in A]; d = F(1)
    for c in range(4):
        p = next((i for i in range(c, 4) if A[i][c] != 0), None)
        if p is None: return F(0)
        if p != c: A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for i in range(c + 1, 4):
            f = A[i][c] / A[c][c]; A[i] = [A[i][j] - f * A[c][j] for j in range(4)]
    return d
assert det(T) != 0, 'T singular'
def mv(M, v): return [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
def qf(E, u, v): return sum(u[i] * E[i][j] * v[j] for i in range(4) for j in range(4))
def read_rule():
    t = nxt()
    if t == 'B': return ('B',)
    if t == 'Q': zm = int(nxt()); nu = [F(int(nxt())) * S for _ in range(4)]; th = [F(int(nxt())) * S for _ in range(4)]; return ('Q', zm, nu, th)
    if t == 'V': sm = int(nxt()); zm = int(nxt()); g = [F(int(nxt())) * S for _ in range(4)]; return ('V', sm, zm, g)
    raise ValueError('bad rule ' + t)
def rule_G(R, x, x0, v):
    """bound for h(x) at vertex configuration v; None if the rule is invalid at x"""
    E = EV[v]; eps = EPS[v]
    if R[0] == 'B': return sum(max(xj, F(0)) for xj in x) / 2
    if R[0] == 'Q':
        _, zm, nu0, th = R
        nu = [nu0[j] - ((x[j] - x0[j]) if (zm >> j) & 1 else 0) for j in range(4)]
        Th = sum(th)
        if min(nu) < 0 or min(th) < 0 or Th <= 0: return None
        w = [x[j] + nu[j] - 2 * th[j] for j in range(4)]
        return qf(E, w, w) / (4 * Th) + sum(w[j] * eps[j] for j in range(4)) / 2 + Th
    _, sm, zm, g = R
    if sm & zm or (sm | zm) != 15 or sm == 0: return None
    gS = sum(g[j] for j in range(4) if (sm >> j) & 1)
    if 1 - gS <= 0: return None
    Th = sum(x[j] for j in range(4) if (sm >> j) & 1) / (2 * (1 - gS))
    if Th <= 0: return None
    for j in range(4):
        if (sm >> j) & 1:
            if x[j] + 2 * Th * g[j] < 0: return None
        elif -x[j] - 2 * Th * g[j] < 0: return None
    kap = 1 + qf(E, g, g) - sum(g[j] * eps[j] for j in range(4))
    return Th * kap
nleaf = 0; nfac = 0
def leaf(v0, h, ax, Rp, Rm):
    fr = [i for i in range(4) if i != ax]
    d0 = mv(T, v0); md0 = [-t for t in d0]
    for c in range(8):
        vc = v0[:]
        for qq in range(3): vc[fr[qq]] += h if (c >> qq) & 1 else -h
        x = mv(T, vc); mx = [-t for t in x]
        for v in range(11):
            Gp = rule_G(Rp, x, d0, v); Gm = rule_G(Rm, mx, md0, v)
            assert Gp is not None and Gm is not None, ('invalid rule', v0, h, c, v)
            L = Gp + Gm; n = qf(EV[v], d0, d0); m = qf(EV[v], d0, x)
            assert m > 0, ('m <= 0', v0, h, c, v)
            assert L <= 0 or L * L * n < m * m, ('corner inequality fails', v0, h, c, v, float(L), float(n), float(m))
def tree(v0, h, ax):
    global nleaf
    t = nxt()
    if t == 'L':
        Rp = read_rule(); Rm = read_rule(); leaf(v0, h, ax, Rp, Rm); nleaf += 1; return
    assert t == 'N'
    fr = [i for i in range(4) if i != ax]; h2 = h / 2
    for a in range(8):
        c = v0[:]
        for qq in range(3): c[fr[qq]] += h2 if (a >> qq) & 1 else -h2
        tree(c, h2, ax)
seen = set()
while pos < len(toks):
    assert nxt() == 'FACET'; ax = int(nxt()); sg = int(nxt()); assert sg in (-1, 1) and 0 <= ax < 4
    seen.add((ax, sg)); v0 = [F(0)] * 4; v0[ax] = F(sg); tree(v0, F(1), ax); nfac += 1
assert seen == {(a, s) for a in range(4) for s in (-1, 1)} and nfac == 8, 'facets missing'
print('CERTIFICATE OK: r0 =', r0, '=', float(r0), '; D =', D, '; leaves', nleaf, '; 8 facets complete; corner inequalities at 11 vertices exact')
