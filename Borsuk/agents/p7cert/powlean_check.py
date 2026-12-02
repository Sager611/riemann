"""Exact checker for P7Pow certificates (power cells, LEAN_CERT.md section 5).  Fractions only.
Rules: B, Q (centre multipliers, nu adapting on zm), M (multipliers given at the 8 corners).  Optional header line 'SYM 1':
only the 4 facets with sg = -1 are present/required.
Usage: powlean_check.py CERT.txt [K]   (no K: full check; K = 0..7: leaves of facet K only; K = -1: structure only (H1-H3, syntax,
all 8 facets).  Full verdict = (K = -1 OK) and (K = 0..7 OK), or the run without K)."""
import sys
from fractions import Fraction as F
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
toks = open(sys.argv[1]).read().split(); pos = 0
ONLY = int(sys.argv[2]) if len(sys.argv) > 2 else None
def nxt():
    global pos; t = toks[pos]; pos += 1; return t
assert nxt() == 'P7POW' and nxt() == '1'
assert nxt() == 'R0'; r0 = F(int(nxt()), int(nxt()))
assert nxt() == 'BETA'; beta = F(int(nxt()), int(nxt()))
assert nxt() == 'D'; Dn = int(nxt()); De = int(nxt()); D = F(Dn, 2 ** De)
assert nxt() == 'SCALE'; K = int(nxt()); S = F(1, 2 ** K)
assert nxt() == 'T'; T = [[F(int(nxt())) * S for j in range(4)] for i in range(4)]
SYM = False
if toks[pos] == 'SYM': nxt(); assert nxt() == '1'; SYM = True   # only facets with sg = -1 required (d <-> -d symmetry)
NEED = [0, 2, 4, 6] if SYM else list(range(8))
assert F(3, 8) < r0 < F(2, 5), 'H1: r0 out of range'
assert D >= (2 - 5 * r0) / (3 * r0 - 1), 'H1: D below dmax'
def Emat(s):
    q = {pr: 1 - s[k] for k, pr in enumerate(PR)}
    q0 = [q[(0, j)] for j in range(1, 5)]
    return [[q0[a] if a == b else (q0[a] + q0[b] - q[(min(a, b) + 1, max(a, b) + 1)]) / 2 for b in range(4)] for a in range(4)]
def cvec(s):
    Dg = [F(0)] * 5
    for k, (a, b) in enumerate(PR): Dg[a] += s[k]; Dg[b] += s[k]
    return [beta * (Dg[j + 1] - Dg[0]) / 2 for j in range(4)]
VERT = [[F(0)] * 10] + [[D if k == kk else F(0) for kk in range(10)] for k in range(10)]
EV = [Emat(s) for s in VERT]; EPS = [[E[j][j] for j in range(4)] for E in EV]; CV = [cvec(s) for s in VERT]
def pd(E):
    L = [[F(0)] * 4 for _ in range(4)]; Dg = [F(0)] * 4
    for j in range(4):
        Dg[j] = E[j][j] - sum(L[j][k] ** 2 * Dg[k] for k in range(j))
        if Dg[j] <= 0: return False
        for i in range(j + 1, 4): L[i][j] = (E[i][j] - sum(L[i][k] * L[j][k] * Dg[k] for k in range(j))) / Dg[j]
    return True
assert all(pd(E) for E in EV), 'H2: vertex Gram not positive definite'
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
assert det(T) != 0, 'H3: T singular'
def mv(M, v): return [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
def qf(E, u, v): return sum(u[i] * E[i][j] * v[j] for i in range(4) for j in range(4))
def read_rule():
    t = nxt()
    if t == 'B': return ('B',)
    if t == 'Q':
        zm = int(nxt()); nu = [F(int(nxt())) * S for _ in range(4)]; th = [F(int(nxt())) * S for _ in range(4)]; t00 = F(int(nxt())) * S
        return ('Q', zm, nu, th, t00)
    if t == 'M':
        ms = []
        for _ in range(8):
            nu = [F(int(nxt())) * S for _ in range(4)]; th = [F(int(nxt())) * S for _ in range(4)]; t00 = F(int(nxt())) * S
            ms.append((nu, th, t00))
        return ('M', ms)
    raise ValueError('bad rule ' + t)
def rule_G(R, x, x0, v, cc):
    E = EV[v]; eps = EPS[v]; c = CV[v]
    if R[0] == 'B': return sum(max(x[j] * c[j], x[j] / 2) for j in range(4))
    if R[0] == 'M': nu, th, t00 = R[1][cc]                    # multipliers given at corner cc
    else:
        _, zm, nu0, th, t00 = R
        nu = [nu0[j] - ((x[j] - x0[j]) if (zm >> j) & 1 else 0) for j in range(4)]
    Th = sum(th); Tp = Th + t00
    if min(nu) < 0 or min(th) < 0 or t00 < 0 or Tp <= 0: return None
    w = [x[j] + nu[j] - 2 * th[j] for j in range(4)]
    return qf(E, w, w) / (4 * Tp) + sum(w[j] * eps[j] for j in range(4)) / 2 - sum(nu[j] * c[j] for j in range(4)) + Th + t00
nleaf = 0
def leaf(v0, h, ax, Rp, Rm):
    fr = [i for i in range(4) if i != ax]
    d0 = mv(T, v0); md0 = [-t for t in d0]
    for cc in range(8):
        vc = v0[:]
        for qq in range(3): vc[fr[qq]] += h if (cc >> qq) & 1 else -h
        x = mv(T, vc); mx = [-t for t in x]
        for v in range(11):
            Gp = rule_G(Rp, x, d0, v, cc); Gm = rule_G(Rm, mx, md0, v, cc)
            assert Gp is not None and Gm is not None, ('invalid rule', v0, h, cc, v)
            L = Gp + Gm; n = qf(EV[v], d0, d0); m = qf(EV[v], d0, x)
            assert m > 0, ('m <= 0', v0, h, cc, v)
            assert L <= 0 or L * L * n < m * m, ('corner inequality fails', v0, h, cc, v, float(L), float(n), float(m))
def tree(v0, h, ax, check):
    global nleaf
    t = nxt()
    if t == 'L':
        Rp = read_rule(); Rm = read_rule()
        if check: leaf(v0, h, ax, Rp, Rm); nleaf += 1
        return
    assert t == 'N'
    fr = [i for i in range(4) if i != ax]; h2 = h / 2
    for a in range(8):
        c = v0[:]
        for qq in range(3): c[fr[qq]] += h2 if (a >> qq) & 1 else -h2
        tree(c, h2, ax, check)
seen = []
while pos < len(toks):
    assert nxt() == 'FACET'; ax = int(nxt()); sg = int(nxt()); assert sg in (-1, 1) and 0 <= ax < 4
    k = 2 * ax + (0 if sg == -1 else 1); seen.append(k); v0 = [F(0)] * 4; v0[ax] = F(sg)
    tree(v0, F(1), ax, ONLY is None or ONLY == k)
if ONLY is None or ONLY == -1:
    assert sorted(seen) == NEED, 'facets missing or extra'
if ONLY == -1: print('STRUCTURE OK (P7Pow): H1-H3, facets', NEED, 'syntax; r0 =', r0, '; beta =', beta, '; D =', D)
elif ONLY is None:
    print('CERTIFICATE OK (P7Pow): r0 =', r0, '=', float(r0), '; beta =', beta, '; D =', D, '; leaves', nleaf, '; facets', NEED, '; exact')
else:
    assert ONLY in seen, 'facet absent'
    print('FACET', ONLY, 'OK: leaves', nleaf, '; r0 =', r0, '; beta =', beta)
