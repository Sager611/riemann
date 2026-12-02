"""tree_check: exact verification of one LP-method tree (agent dr5).  Trusted part: Fraction arithmetic below; HiGHS (scipy) only proposes
dual vectors.  Usage: tree_check.py TREE.pkl [AGG.npz]
Checks: (H) Q_j rows rebuilt exactly (qbuild), PSD cut rows exactly from dyadic vectors; y-box bounds verified by safe dual bounds;
T invertible; facets (SYM 1) and tree syntax; (L) every leaf: 8 corners x 2 sides multipliers valid (>= 0, T' > 0), and for every piece k of
n-range: safe dual bound of max_{y in Q_j, piece k} [G+ + G- - l_k] < 0.  Prints CERTIFICATE OK or raises."""
import sys, pickle, time, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
from boxlib import PR, kk
d = pickle.load(open(sys.argv[1], 'rb')); NM = 10; SC = 24
T0, T1 = d['slice']; NPIECE = 6
# ---------- exact data
def F_(x): return Fr(x) if not isinstance(x, Fr) else x
A_f = np.array(d['Q']['A'], float); b_f = np.array(d['Q']['b'], float)
for row in A_f: assert all(float(v).is_integer() for v in row[:10]) and row[10] == 0, 'facet rows must be integer'
psd = [np.array(v, float) for v in d['Q']['psd']]
for v in psd: assert all(float(t * 2**20).is_integer() for t in v), 'psd vectors must be dyadic'
def psd_row_exact(v):
    v = [Fr(t) for t in v]; row = [Fr(0)] * 11
    for k, (a, b) in enumerate(PR): row[k] = -v[a] * v[b]
    row[10] = -sum(v) ** 2; return row, -sum(v[a] * v[b] for a, b in PR)
ROWS = [[Fr(t) for t in r] for r in A_f]; RHS = [Fr(t) for t in b_f]
for v in psd:
    r_, h_ = psd_row_exact(v); ROWS.append(r_); RHS.append(h_)
ROWS_f = np.array([[float(t) for t in r] for r in ROWS]); RHS_f = np.array([float(t) for t in RHS])
B0 = [(Fr(lo), Fr(hi)) for lo, hi in d['Q']['bounds']]
# check the rebuilt rows equal qbuild's (when the agg file is given)
if len(sys.argv) > 2:
    G = np.load(sys.argv[2]); QD = qbuild.build(str(T0) if T0 != 0 else '0', str(T1), G)
    assert np.array_equal(QD['A'], A_f) and np.array_equal(QD['b'], b_f), 'Q rows differ from qbuild'
    assert [tuple(map(float, t)) for t in QD['bounds']] == [tuple(map(float, t)) for t in d['Q']['bounds']], 'Q bounds differ from qbuild'
NEG_INF = None
def _bound(c0, c, R, H, y, box):
    """exact: for any y >= 0, max c0 + c.v over {R v <= H, v in box} <= c0 + y.H + sum_k max(e_k lo_k, e_k hi_k), e = c - R'y."""
    bound = Fr(c0); e = list(c); n = len(c)
    for i in np.flatnonzero(y > 1e-14):
        yi = Fr(float(y[i])); bound += yi * H[i]
        for k in range(n):
            if R[i][k] != 0: e[k] -= yi * R[i][k]
    for k in range(n):
        lo, hi = box[k]; bound += max(e[k] * lo, e[k] * hi)
    return bound
def safe_max(c0, c, rows_extra=(), box=None):
    """exact upper bound of c0 + c.y over {ROWS y <= RHS, rows_extra, y in box}; dual proposed by HiGHS.  Returns NEG_INF if the set is
    empty (proved by a phase-1 safe bound: max(-t) < 0 over {R y - t <= H, y in box, 0 <= t <= 1})."""
    box = box or BOX
    R = ROWS + [r for r, h in rows_extra]; H = RHS + [h for r, h in rows_extra]
    Rf = np.vstack([ROWS_f] + [np.array([[float(t) for t in r]]) for r, h in rows_extra]) if rows_extra else ROWS_f
    Hf = np.r_[RHS_f, [float(h) for r, h in rows_extra]] if rows_extra else RHS_f
    bf = [(float(lo), float(hi)) for lo, hi in box]
    res = linprog(-np.array([float(t) for t in c]), A_ub=Rf, b_ub=Hf, bounds=bf, method='highs')
    if res.status == 0:
        return _bound(c0, c, R, H, -res.ineqlin.marginals, box)
    assert res.status == 2, res.message
    R1 = [list(r) + [Fr(-1)] for r in R]; R1f = np.c_[Rf, -np.ones(len(Rf))]
    res = linprog(np.r_[np.zeros(len(c)), 1.0], A_ub=R1f, b_ub=Hf, bounds=bf + [(0, 1)], method='highs')
    assert res.status == 0, res.message
    b1 = _bound(0, [Fr(0)] * len(c) + [Fr(-1)], R1, H, -res.ineqlin.marginals, list(box) + [(Fr(0), Fr(1))])
    assert b1 < 0, ('emptiness not proved', float(b1))
    return NEG_INF
# ---------- claimed y-box (stored by the generator, dyadic): verify Q_j ⊆ box, then use it
BOX = B0
CB = [(Fr(float(lo)), Fr(float(hi))) for lo, hi in zip(d['Q']['ylo'], d['Q']['yhi'])]
for k in range(11):
    c = [Fr(0)] * 11; c[k] = Fr(1); ub = safe_max(0, c, box=B0)
    c[k] = Fr(-1); lb = -safe_max(0, c, box=B0)
    assert lb >= CB[k][0] and ub <= CB[k][1], ('box claim fails', k, float(lb), float(ub), float(CB[k][0]), float(CB[k][1]))
    assert B0[k][0] <= CB[k][0] and CB[k][1] <= B0[k][1]
BOX = CB
# ---------- geometry
EK = []
def Emat(s):
    q = [1 - t for t in s]; Q = [[Fr(0)] * 5 for _ in range(5)]
    for k, (a, b) in enumerate(PR): Q[a][b] = Q[b][a] = q[k]
    return [[Q[0][j+1] if j == l else (Q[0][j+1] + Q[0][l+1] - Q[j+1][l+1]) / 2 for l in range(4)] for j in range(4)]
Ez = Emat([Fr(0)] * 10); EKb = [[[Emat([Fr(int(i == k)) for i in range(10)])[j][l] - Ez[j][l] for l in range(4)] for j in range(4)] for k in range(10)]
cell = d['info']['cell']; p = [cell] + [a for a in range(5) if a != cell]
sg = [kk(p[a], p[b]) for a, b in PR]
Ey = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(11)]
for kp in range(10):
    for j in range(4):
        for l in range(4): Ey[sg[kp]][j][l] += EKb[kp][j][l]
W0 = [Fr(float(t)) for t in d['W0']]; Wm = [[Fr(float(t)) for t in row] for row in d['Wm']]
c0v = [(W0[p[j+1]] - W0[p[0]]) / 2 for j in range(4)]; cyv = [[(Wm[p[j+1]][k] - Wm[p[0]][k]) / 2 for j in range(4)] for k in range(11)]
e0 = [Ez[j][j] for j in range(4)]; ey = [[Ey[k][j][j] for j in range(4)] for k in range(11)]
def qf(M, u, v): return sum(u[i] * M[i][j] * v[j] for i in range(4) for j in range(4) if M[i][j] != 0)
def G_aff(x, m):
    nu, th, t00 = m[:4], m[4:8], m[8]; Th = sum(th); Tp = Th + t00
    assert min(nu) >= 0 and min(th) >= 0 and t00 >= 0 and Tp > 0, 'invalid multipliers'
    w = [x[j] + nu[j] - 2 * th[j] for j in range(4)]
    g0 = qf(Ez, w, w) / (4 * Tp) + sum(w[j] * e0[j] for j in range(4)) / 2 - sum(nu[j] * c0v[j] for j in range(4)) + Th + t00
    g = [qf(Ey[k], w, w) / (4 * Tp) + sum(w[j] * ey[k][j] for j in range(4)) / 2 - sum(nu[j] * cyv[k][j] for j in range(4)) for k in range(11)]
    return g0, g
Tm = [[Fr(int(d['Tint'][i][j]), 2**SC) for j in range(4)] for i in range(4)]
def mv(M, v): return [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
def det4(M):
    A = [r[:] for r in M]; dt = Fr(1)
    for c in range(4):
        pv = next((i for i in range(c, 4) if A[i][c] != 0), None)
        if pv is None: return Fr(0)
        if pv != c: A[c], A[pv] = A[pv], A[c]; dt = -dt
        dt *= A[c][c]
        for i in range(c + 1, 4):
            f = A[i][c] / A[c][c]; A[i] = [A[i][j] - f * A[c][j] for j in range(4)]
    return dt
assert det4(Tm) != 0, 'T singular'
def aff_range(c0, ck):
    lo = c0 + sum(min(ck[k] * BOX[k][0], ck[k] * BOX[k][1]) for k in range(11)); hi = c0 + sum(max(ck[k] * BOX[k][0], ck[k] * BOX[k][1]) for k in range(11))
    return lo, hi
import math
def corner_claim(xc, d0, mp, mm):
    gp0, gp = G_aff(xc, mp); gm0, gm = G_aff([-t for t in xc], mm)
    n0 = qf(Ez, d0, d0); nk = [qf(Ey[k], d0, d0) for k in range(11)]
    dl = [xc[j] - d0[j] for j in range(4)]; dl0 = qf(Ez, d0, dl); dlk = [qf(Ey[k], d0, dl) for k in range(11)]
    nlo, nhi = aff_range(n0, nk); dlo, dhi = aff_range(dl0, dlk); dmax = max(abs(dlo), abs(dhi))
    assert nlo > 0
    r0 = Fr(math.floor(math.sqrt(float(nlo)) * 2**20), 2**20); r1 = Fr(math.ceil(math.sqrt(float(nhi)) * 2**20), 2**20)
    while r0 * r0 > nlo: r0 -= Fr(1, 2**20)
    while r1 * r1 < nhi: r1 += Fr(1, 2**20)
    rs = [r0 + (r1 - r0) * i / NPIECE for i in range(NPIECE + 1)]
    worst = None
    for i in range(NPIECE):
        ra, rb = rs[i], rs[i + 1]; inr = 2 / (ra + rb); cc = dmax * max(abs(1 / ra - inr), abs(1 / rb - inr))
        l0 = ra + (n0 - ra * ra) / (ra + rb) + dl0 * inr - cc; lk = [nk[k] / (ra + rb) + dlk[k] * inr for k in range(11)]
        obj0 = gp0 + gm0 - l0; objk = [gp[k] + gm[k] - lk[k] for k in range(11)]
        extra = [(nk, rb * rb - n0), ([-t for t in nk], n0 - ra * ra)]
        bnd = safe_max(obj0, objk, extra)
        if bnd is NEG_INF: continue   # piece proved empty
        assert bnd < 0, ('corner claim fails', float(bnd))
        worst = bnd if worst is None or bnd > worst else worst
    return worst
toks = d['out']; pos = 0; nleaf = 0; worst = None; t0 = time.time(); facets = []
def tree(v0, h, ax):
    global pos, nleaf, worst
    t = toks[pos]; pos += 1
    if t[0] == 'L':
        fr = [i for i in range(4) if i != ax]; d0 = mv(Tm, v0); zs = t[1]
        for c in range(8):
            u = v0[:]
            for q in range(3): u[fr[q]] += h if (c >> q) & 1 else -h
            xc = mv(Tm, u); z = [Fr(float(v)) for v in zs[c]]
            w = corner_claim(xc, d0, z[:NM], z[NM:2*NM])
            if w is not None and (worst is None or w > worst): worst = w
        nleaf += 1; return
    assert t[0] == 'N', ('bad token', t)
    fr = [i for i in range(4) if i != ax]; h2 = h / 2
    for a in range(8):
        c = v0[:]
        for q in range(3): c[fr[q]] += h2 if (a >> q) & 1 else -h2
        tree(c, h2, ax)
seen = []
while pos < len(toks):
    t = toks[pos]; pos += 1; assert t[0] == 'FACET'
    ax, sgn = t[1], t[2]; assert sgn == -1; seen.append(ax); v0 = [Fr(0)] * 4; v0[ax] = Fr(sgn)
    tree(v0, Fr(1), ax)
assert sorted(seen) == [0, 1, 2, 3], 'facets'
print('CERTIFICATE OK (dr5 slice tree): slice', (T0, T1), 'cell', cell, 'leaves', nleaf, 'worst bound', float(worst), 't', round(time.time() - t0, 1))



