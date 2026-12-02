"""P7Pow (power cells, weights beta*D_a) certificate for the Lean checker (agent lean4); beta = 0: contact cells.
Changes w.r.t. gen_cert.py: per vertex v an offset vector c_v (cell: a_j >= c_v,j = beta (D_{j+1} - D_0)/2), per side an
extra multiplier t >= 0 for |x - p_0| <= 1 (Theta' = sum theta + t), G = w'Ew/(4 Theta') + <w,eps>/2 - <nu, c> + Theta'.
Leaf data: nu+ (4) th+ (4) t+ nu- (4) th- (4) t- = 18 numerators over 2^24.
Original docstring follows.  Semantics = Borsuk/agents/lean4/p7lean/P7Check.lean.
Directions d = T v, v on the surface of [-1,1]^4: facet f = 2k + (0 if s = +1 else 1), v_k = s, free coordinates in a box
(centre c, half-widths sg) refined by binary splits.  Leaf: multipliers (nu+, th+, nu-, th-) in (2^-24 Z_{>=0})^16, shared by
the 11 vertex Gram matrices E_v of Delta = conv{0, D e_ab} (cell-0 frame).  Checker per leaf and vertex (exact rationals):
  rad_j = sum_i sg_i |T[j, f(i)]|;  P_j = 0 if nu_j >= rad_j (masked: nu_j(d) = nu_j -+ (d - d0)_j) else 1
  d0 = T c_full; w+ = d0 + nu+ - 2 th+; w- = -d0 + nu- - 2 th-; N = d0'E d0; n = sqrtUp(N) (n^2 >= N)
  A = w+'E w+/(4 Th+) + <w+, eps>/2 + Th+ + w-'E w-/(4 Th-) + <w-, eps>/2 + Th- - N/n
  g = P+ (E w+/(2 Th+) + eps/2) - P- (E w-/(2 Th-) + eps/2) - E d0/n;  Q = P+ E P+/(4 Th+) + P- E P-/(4 Th-)
  require A + sum_i sg_i |(Tf' g)_i| + sum_il sg_i sg_l |(Tf' Q Tf)_il| <= -ETA.
Usage: gen_cert.py R0NUM R0DEN DNUM DDEN OUT [MAXDEPTH]   (D >= dmax(r0) = (2 - 5 r0)/(3 r0 - 1), rational)"""
import sys
import time
import math
from fractions import Fraction as F
import numpy as np
import cvxpy as cp

r0 = F(int(sys.argv[1]), int(sys.argv[2]))
D = F(int(sys.argv[3]), int(sys.argv[4]))
BETA = F(int(sys.argv[5]), int(sys.argv[6]))
OUT = sys.argv[7]
MAXDEPTH = int(sys.argv[8]) if len(sys.argv) > 8 else 30
dmax = (2 - 5 * r0) / (3 * r0 - 1)
assert 3 * r0 > 1 and r0 > F(3, 8) and D >= dmax and D < 1, (dmax, D)
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
SCALE = 2 ** 24
ETA = F(1, 2 ** 24)
SQK = 30


def gram(q):
    E = [[None] * 4 for _ in range(4)]
    for j in range(4):
        for k in range(4):
            if j == k:
                E[j][k] = q[(0, j + 1)]
            else:
                a, b = sorted((j + 1, k + 1))
                E[j][k] = (q[(0, j + 1)] + q[(0, k + 1)] - q[(a, b)]) / 2
    return E


VQ = []
for v in range(11):
    q = {p: F(1) for p in PR}
    if v > 0:
        q[PR[v - 1]] = 1 - D
    VQ.append(gram(q))
def offsets(v):
    """c_v,j = beta (D_{j+1} - D_0)/2, D_a = sum of defects of the edges at a (vertex v: defect D on pair v-1)"""
    Ddef = [F(0)] * 5
    if v > 0:
        a, b = PR[v - 1]
        Ddef[a] += D
        Ddef[b] += D
    return [BETA * (Ddef[j + 1] - Ddef[0]) / 2 for j in range(4)]


CQ = [offsets(v) for v in range(11)]
CF = [np.array([float(x) for x in c]) for c in CQ]
VF = [np.array([[float(x) for x in row] for row in E]) for E in VQ]
TQ = [[(F(1) if i == j else F(0)) - F(1, 7) for j in range(4)] for i in range(4)]
TF = np.array([[float(x) for x in row] for row in TQ])


def succ_above(k, i):
    return i if i < k else i + 1


# ---------------- exact checker (mirror of the Lean checker)
def sqrt_up(N):
    m = math.ceil(N * 4 ** SQK)
    s = math.isqrt(m)
    return F(s + 1, 2 ** SQK)


def check_leaf_exact(k, s, c, sg, m):
    nu1, th1, t1, nu2, th2, t2 = m
    if any(x < 0 for x in nu1 + th1 + nu2 + th2 + [t1, t2]):
        return False, None
    Th1, Th2 = sum(th1) + t1, sum(th2) + t2
    if Th1 <= 0 or Th2 <= 0:
        return False, None
    cf = [None] * 4
    for i in range(3):
        cf[succ_above(k, i)] = c[i]
    cf[k] = F(s)
    d0 = [sum(TQ[j][l] * cf[l] for l in range(4)) for j in range(4)]
    cols = [succ_above(k, i) for i in range(3)]
    rad = [sum(sg[i] * abs(TQ[j][cols[i]]) for i in range(3)) for j in range(4)]
    P1 = [0 if nu1[j] >= rad[j] else 1 for j in range(4)]
    P2 = [0 if nu2[j] >= rad[j] else 1 for j in range(4)]
    w1 = [d0[j] + nu1[j] - 2 * th1[j] for j in range(4)]
    w2 = [-d0[j] + nu2[j] - 2 * th2[j] for j in range(4)]
    worst = None
    for E, cv in zip(VQ, CQ):
        eps = [E[j][j] for j in range(4)]
        Ew1 = [sum(E[j][l] * w1[l] for l in range(4)) for j in range(4)]
        Ew2 = [sum(E[j][l] * w2[l] for l in range(4)) for j in range(4)]
        Ed0 = [sum(E[j][l] * d0[l] for l in range(4)) for j in range(4)]
        N = sum(d0[j] * Ed0[j] for j in range(4))
        n = sqrt_up(N)
        A = (sum(w1[j] * Ew1[j] for j in range(4)) / (4 * Th1) + sum(w1[j] * eps[j] for j in range(4)) / 2 + Th1
             + sum(w2[j] * Ew2[j] for j in range(4)) / (4 * Th2) + sum(w2[j] * eps[j] for j in range(4)) / 2 + Th2 - N / n
             - sum(nu1[j] * cv[j] for j in range(4)) - sum(nu2[j] * cv[j] for j in range(4)))
        g = [P1[j] * (Ew1[j] / (2 * Th1) + eps[j] / 2) - P2[j] * (Ew2[j] / (2 * Th2) + eps[j] / 2) - Ed0[j] / n
             + (1 - P1[j]) * cv[j] - (1 - P2[j]) * cv[j] for j in range(4)]
        Q = [[P1[j] * E[j][l] * P1[l] / (4 * Th1) + P2[j] * E[j][l] * P2[l] / (4 * Th2) for l in range(4)] for j in range(4)]
        lin = sum(sg[i] * abs(sum(TQ[j][cols[i]] * g[j] for j in range(4))) for i in range(3))
        TQT = [[sum(TQ[j][cols[i]] * Q[j][mm] * TQ[mm][cols[ll]] for j in range(4) for mm in range(4)) for ll in range(3)] for i in range(3)]
        quad = sum(sg[i] * sg[ll] * abs(TQT[i][ll]) for i in range(3) for ll in range(3))
        val = A + lin + quad
        worst = val if worst is None else max(worst, val)
        if val > -ETA:
            return False, worst
    return True, worst


# ---------------- float search
d0p = cp.Parameter(4)
nvp = cp.Parameter(11)
nup, thp, num, thm = (cp.Variable(4, nonneg=True) for _ in range(4))
tp, tm = cp.Variable(nonneg=True), cp.Variable(nonneg=True)
tt = cp.Variable()
wp = d0p + nup - 2 * thp
wm = -d0p + num - 2 * thm
Thp, Thm = cp.sum(thp) + tp, cp.sum(thm) + tm
cons = [Thp >= 1e-7, Thm >= 1e-7]
for v, E in enumerate(VF):
    L = np.linalg.cholesky(E)
    eps = np.diag(E)
    cons.append(cp.quad_over_lin(L.T @ wp, 4 * Thp) + eps @ wp / 2 + Thp - CF[v] @ nup
                + cp.quad_over_lin(L.T @ wm, 4 * Thm) + eps @ wm / 2 + Thm - CF[v] @ num - nvp[v] <= tt)
prob = cp.Problem(cp.Minimize(tt), cons)
THMIN = 2.0 ** -20


def full(k, s, c):
    return np.insert(np.asarray(c, float), k, s)


def solve(d0):
    d0p.value = d0
    nvp.value = np.array([np.sqrt(d0 @ E @ d0) for E in VF])
    try:
        prob.solve(solver=cp.CLARABEL, warm_start=True)
    except Exception:
        return None
    if nup.value is None:
        return None
    return (np.maximum(nup.value, 0), np.maximum(thp.value, 0), max(float(tp.value), 0.0),
            np.maximum(num.value, 0), np.maximum(thm.value, 0), max(float(tm.value), 0.0))


def side_terms(e0, nu, th, t, rad, sign):
    Th = th.sum() + t
    P = np.where(nu >= rad, 0.0, 1.0)
    w = e0 + nu - 2 * th
    out = []
    for E, cv in zip(VF, CF):
        eps = np.diag(E)
        out.append((w @ E @ w / (4 * Th) + eps @ w / 2 + Th - nu @ cv,
                    P * (E @ w / (2 * Th) + eps / 2) + sign * (1 - P) * cv, (P[:, None] * E * P[None, :]) / (4 * Th)))
    return out


def leaf_bound(k, s, c, sg, m):
    nu1, th1, t1, nu2, th2, t2 = m
    if th1.sum() + t1 <= 0 or th2.sum() + t2 <= 0:
        return np.inf
    d0 = TF @ full(k, s, c)
    Tf = np.delete(TF, k, axis=1)
    sgv = np.asarray(sg, float)
    rad = np.abs(Tf) @ sgv
    S1 = side_terms(d0, nu1, th1, t1, rad, 1.0)
    S2 = side_terms(-d0, nu2, th2, t2, rad, 1.0)
    worst = -np.inf
    for v, E in enumerate(VF):
        n = np.sqrt(d0 @ E @ d0)
        A = S1[v][0] + S2[v][0] - n
        g = S1[v][1] - S2[v][1] - E @ d0 / n
        Q = S1[v][2] + S2[v][2]
        worst = max(worst, A + sgv @ np.abs(Tf.T @ g) + sgv @ np.abs(Tf.T @ Q @ Tf) @ sgv)
    return worst


def zero_side(e0, rad):
    th = np.maximum(THMIN, (rad + e0) / 2)
    return -e0 + 2 * th, th, 0.0


def candidates(k, s, c, sg, m):
    d0 = TF @ full(k, s, c)
    Tf = np.delete(TF, k, axis=1)
    rad = np.abs(Tf) @ np.asarray(sg, float)
    z1, z2 = zero_side(d0, rad), zero_side(-d0, rad)
    nu1, th1, t1, nu2, th2, t2 = m
    return [m, (z1[0], z1[1], z1[2], nu2, th2, t2), (nu1, th1, t1, z2[0], z2[1], z2[2]), (z1[0], z1[1], z1[2], z2[0], z2[1], z2[2])]


def rationalise(m, k, s, c, sg):
    """round multipliers to 2^-24: nu up (keeps masks), theta to nearest (>= 1 unit), t to nearest (>= 0)"""
    nu1, th1, t1, nu2, th2, t2 = m
    up = lambda x: [F(math.ceil(float(t) * SCALE), SCALE) for t in x]
    th = lambda x: [F(max(1, round(float(t) * SCALE)), SCALE) for t in x]
    tq = lambda t: F(max(0, round(float(t) * SCALE)), SCALE)
    return (up(nu1), th(th1), tq(t1), up(nu2), th(th2), tq(t2))


stats = {'leaves': 0, 'solves': 0, 'fail': 0, 'exact_rej': 0}
toks = []


def try_leaf(k, s, c, sg, m):
    if m is None:
        return None
    best = None
    for cand in candidates(k, s, c, sg, m):
        b = leaf_bound(k, s, c, sg, cand)
        if b <= -2 * float(ETA) and (best is None or b < best[0]):
            best = (b, cand)
    if best is None:
        return None
    mq = rationalise(best[1], k, s, c, sg)
    ok, _ = check_leaf_exact(k, s, [F(x) for x in c], [F(x) for x in sg], mq)
    if not ok:
        stats['exact_rej'] += 1
        return None
    return mq


def rec(k, s, c, sg, m_parent, depth):
    """c, sg: tuples of Fractions (dyadic)"""
    cf = [float(x) for x in c]
    sgf = [float(x) for x in sg]
    mq = try_leaf(k, s, cf, sgf, m_parent) if m_parent is not None else None
    m_new = None
    if mq is None:
        m_new = solve(TF @ full(k, s, cf))
        stats['solves'] += 1
        mq = try_leaf(k, s, cf, sgf, m_new)
    if mq is not None:
        stats['leaves'] += 1
        flat = mq[0] + mq[1] + [mq[2]] + mq[3] + mq[4] + [mq[5]]
        toks.append('L ' + ' '.join(str(int(x * SCALE)) for x in flat))
        return True
    if depth >= MAXDEPTH:
        stats['fail'] += 1
        print('FAIL', k, s, cf, sgf, flush=True)
        toks.append('L ' + ' '.join(['0'] * 18))
        return False
    ax = max(range(3), key=lambda i: (sg[i], -i))
    toks.append('N %d' % ax)
    h = sg[ax] / 2
    sg2 = tuple(h if i == ax else sg[i] for i in range(3))
    mp = m_new if m_new is not None else m_parent
    okl = rec(k, s, tuple(c[i] - h if i == ax else c[i] for i in range(3)), sg2, mp, depth + 1)
    okr = rec(k, s, tuple(c[i] + h if i == ax else c[i] for i in range(3)), sg2, mp, depth + 1)
    return okl and okr


t0 = time.time()
allok = True
import os
FACETS = [0] if os.environ.get('ONLY0') else list(range(8))
for f in FACETS:
    k, s = f // 2, (1 if f % 2 == 0 else -1)
    before = dict(stats)
    ok = rec(k, s, (F(0), F(0), F(0)), (F(1), F(1), F(1)), None, 0)
    allok = allok and ok
    print('facet', f, 'leaves', stats['leaves'] - before['leaves'], 'solves', stats['solves'] - before['solves'],
          'fails', stats['fail'] - before['fail'], 'time %.0f' % (time.time() - t0), flush=True)
with open(OUT, 'w') as fh:
    fh.write('P7POWCERT r0 %s D %s BETA %s T 7 SCALE %d ETA %d SQK %d\n' % (r0, D, BETA, SCALE, 24, SQK))
    fh.write('\n'.join(toks) + '\n')
print('total', stats, 'allok', allok, 'time %.0f s' % (time.time() - t0))
