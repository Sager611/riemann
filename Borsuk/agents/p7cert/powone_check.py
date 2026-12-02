"""Exact checker for P7ONE certificates (agent p7cert, DR_note T3): ONE five-contact configuration (exact rational contacts, equal norms,
from the JSON named in the header) and an explicit power diagram with weights W.  Verifies, for the cell of contact CELL relabelled to 0,
that the corner-form inequality holds at every leaf (single vertex s* = (1 - |p_a - p_b|^2)), with c_j = (W_j - W_0)/2.
Conclusion: {x : |x - p_CELL|^2 - w_CELL <= |x - p_j|^2 - w_j for all j, |x - p_a| <= 1 for all a} has diameter < 1.  Fractions only.
Usage: powone_check.py CERT.txt"""
import json
import sys
from fractions import Fraction as F
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
toks = open(sys.argv[1]).read().split(); pos = 0
ONLY = int(sys.argv[2]) if len(sys.argv) > 2 else None
def nxt():
    global pos; t = toks[pos]; pos += 1; return t
assert nxt() == 'P7ONE' and nxt() == '1'
assert nxt() == 'CONF'; CONFP = nxt(); assert nxt() == 'CELL'; CELL = int(nxt()); assert nxt() == 'W'; WQ = [F(t) for t in nxt().split(',')]
assert nxt() == 'SCALE'; K = int(nxt()); S = F(1, 2 ** K)
assert nxt() == 'T'; T = [[F(int(nxt())) * S for j in range(4)] for i in range(4)]
SYM = False
if toks[pos] == 'SYM': nxt(); assert nxt() == '1'; SYM = True   # only facets with sg = -1 required (d <-> -d symmetry)
NEED = [0, 2, 4, 6] if SYM else list(range(8))
PQ = [[F(t) for t in p] for p in json.load(open(CONFP))['contacts']]
assert len(PQ) == 5 and len(WQ) == 5 and 0 <= CELL < 5
NR = [sum(t * t for t in p) for p in PQ]; assert all(v == NR[0] for v in NR), 'H1: contacts not on one sphere about 0'
perm = [CELL] + [i for i in range(5) if i != CELL]; PP = [PQ[i] for i in perm]; WP = [WQ[i] for i in perm]
SSTAR = [1 - sum((PP[i][t] - PP[j][t]) ** 2 for t in range(4)) for (i, j) in PR]
assert all(v >= 0 for v in SSTAR), 'H1: a contact distance exceeds 1'
def Emat(s):
    q = {pr: 1 - s[k] for k, pr in enumerate(PR)}
    q0 = [q[(0, j)] for j in range(1, 5)]
    return [[q0[a] if a == b else (q0[a] + q0[b] - q[(min(a, b) + 1, max(a, b) + 1)]) / 2 for b in range(4)] for a in range(4)]
VERT = [SSTAR]
EV = [Emat(s) for s in VERT]; EPS = [[E[j][j] for j in range(4)] for E in EV]; CV = [[(WP[j + 1] - WP[0]) / 2 for j in range(4)]]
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
        for v in range(len(VERT)):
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
if ONLY is None:
    print('CERTIFICATE OK (P7ONE): conf', CONFP, '; cell', CELL, '; W', [str(w) for w in WQ], '; leaves', nleaf, '; facets', NEED, '; exact')
else:
    assert ONLY in seen or ONLY == -1, 'facet absent'
    print('FACET', ONLY, 'OK: leaves', nleaf)
