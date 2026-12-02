"""Prototype (float) of a Lean-friendly P7 certificate: fixed multipliers per direction patch, shared by the 11
vertex configurations; leaf bound = A + sigma*sum|T_f^T g| + kappa*sigma^2*sum|T_f^T E T_f| <= -eta (per vertex).
Directions d = T v, v on the surface of [-1,1]^4, facets (k, s), octree on the free coordinates.
Usage: proto_gen.py R0NUM R0DEN [FACETS] [MINSIG]"""
import sys
import time
import itertools
from fractions import Fraction as F
import numpy as np
import cvxpy as cp

r0 = F(int(sys.argv[1]), int(sys.argv[2]))
facets = [int(t) for t in sys.argv[3].split(',')] if len(sys.argv) > 3 else list(range(8))
MINSIG = float(sys.argv[4]) if len(sys.argv) > 4 else 1 / 256
D = (2 - 5 * r0) / (3 * r0 - 1)
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def gram(q):
    E = np.zeros((4, 4))
    for j in range(4):
        for k in range(4):
            if j == k:
                E[j, k] = q[(0, j + 1)]
            else:
                a, b = sorted((j + 1, k + 1))
                E[j, k] = (q[(0, j + 1)] + q[(0, k + 1)] - q[(a, b)]) / 2
    return E


Vs = []
for v in range(11):
    q = {p: 1.0 for p in PR}
    if v > 0:
        q[PR[v - 1]] = 1 - float(D)
    Vs.append(gram(q))
for E in Vs:
    assert np.linalg.eigvalsh(E).min() > 0
T = np.eye(4) - np.ones((4, 4)) / 7
ETA = 2.0 ** -24
d0p = cp.Parameter(4)
nvp = cp.Parameter(11)
nup, thp, num, thm = (cp.Variable(4, nonneg=True) for _ in range(4))
tt = cp.Variable()
wp = d0p + nup - 2 * thp
wm = -d0p + num - 2 * thm
Thp, Thm = cp.sum(thp), cp.sum(thm)
cons = [Thp >= 1e-7, Thm >= 1e-7]
for v, E in enumerate(Vs):
    L = np.linalg.cholesky(E)
    eps = np.diag(E)
    Gp = cp.quad_over_lin(L.T @ wp, 4 * Thp) + eps @ wp / 2 + Thp
    Gm = cp.quad_over_lin(L.T @ wm, 4 * Thm) + eps @ wm / 2 + Thm
    cons.append(Gp + Gm - nvp[v] <= tt)
prob = cp.Problem(cp.Minimize(tt), cons)


def full(k, s, c):
    return np.insert(np.asarray(c, float), k, s)


def solve(d0):
    d0p.value = d0
    nvp.value = np.array([np.sqrt(d0 @ E @ d0) for E in Vs])
    prob.solve(solver=cp.CLARABEL, warm_start=True)
    return (np.maximum(nup.value, 0), np.maximum(thp.value, 0), np.maximum(num.value, 0), np.maximum(thm.value, 0)), tt.value


MASKTH = 1e-9
THMIN = 2.0 ** -20


def side_terms(e0, nu, th, rad, Vs_):
    """Per vertex: (A, g-contribution, Q) of one side with direction e0 (+d0 or -d0); masks where nu >= rad.
    Returns list over vertices of (A_v, h_v, Q_v) with g-contribution h_v (as a vector in z, sign handled by caller)."""
    Th = th.sum()
    P = np.where(nu >= rad + MASKTH, 0.0, 1.0)
    w = e0 + nu - 2 * th
    out = []
    for E in Vs_:
        eps = np.diag(E)
        A = w @ E @ w / (4 * Th) + eps @ w / 2 + Th
        h = P * (E @ w / (2 * Th) + eps / 2)
        Q = (P[:, None] * E * P[None, :]) / (4 * Th)
        out.append((A, h, Q))
    return out


def zero_side(e0, rad):
    """a = 0 rule: Z = all, w0 = 0: theta_j = max(THMIN, (rad_j + e0_j)/2), nu = -e0 + 2 theta >= rad."""
    th = np.maximum(THMIN, (rad + e0) / 2)
    nu = -e0 + 2 * th
    return nu, th


def leaf_bound(k, s, c, sig, m):
    nu1, th1, nu2, th2 = m
    if th1.sum() <= 0 or th2.sum() <= 0:
        return np.inf
    v0 = full(k, s, c)
    d0 = T @ v0
    Tf = np.delete(T, k, axis=1)
    rad = sig * np.abs(Tf).sum(axis=1)
    S1 = side_terms(d0, nu1, th1, rad, Vs)
    S2 = side_terms(-d0, nu2, th2, rad, Vs)
    worst = -np.inf
    for v, E in enumerate(Vs):
        n = np.sqrt(d0 @ E @ d0)
        A = S1[v][0] + S2[v][0] - n
        g = S1[v][1] - S2[v][1] - E @ d0 / n
        Q = S1[v][2] + S2[v][2]
        b = np.abs(Tf.T @ g).sum() * sig
        C = np.abs(Tf.T @ Q @ Tf).sum() * sig * sig
        worst = max(worst, A + b + C)
    return worst


def candidates(k, s, c, sig, m):
    """the SOCP multipliers and their variants with the a = 0 rule on either side"""
    v0 = full(k, s, c)
    d0 = T @ v0
    Tf = np.delete(T, k, axis=1)
    rad = sig * np.abs(Tf).sum(axis=1)
    z1 = zero_side(d0, rad)
    z2 = zero_side(-d0, rad)
    nu1, th1, nu2, th2 = m
    return [m, (z1[0], z1[1], nu2, th2), (nu1, th1, z2[0], z2[1]), (z1[0], z1[1], z2[0], z2[1])]


def best_leaf(k, s, c, sig, m):
    best = (np.inf, None)
    for cand in candidates(k, s, c, sig, m):
        b = leaf_bound(k, s, c, sig, cand)
        if b < best[0]:
            best = (b, cand)
    return best


stats = {'leaves': 0, 'solves': 0, 'fail': 0, 'inherit': 0}


def rec(k, s, c, sig, m_parent, depth):
    if m_parent is not None and best_leaf(k, s, c, sig, m_parent)[0] <= -ETA:
        stats['leaves'] += 1
        stats['inherit'] += 1
        return
    m, val = solve(T @ full(k, s, c))
    stats['solves'] += 1
    if best_leaf(k, s, c, sig, m)[0] <= -ETA:
        stats['leaves'] += 1
        return
    if sig <= MINSIG:
        stats['fail'] += 1
        print('FAIL', k, s, c, sig, val, flush=True)
        return
    h = sig / 2
    for sg in itertools.product((-1, 1), repeat=3):
        rec(k, s, tuple(c[i] + sg[i] * h for i in range(3)), h, m, depth + 1)


t0 = time.time()
for f in facets:
    k, s = f // 2, (1 if f % 2 == 0 else -1)
    before = dict(stats)
    rec(k, s, (0.0, 0.0, 0.0), 1.0, None, 0)
    print('facet', f, 'k', k, 's', s, 'leaves', stats['leaves'] - before['leaves'], 'solves', stats['solves'] - before['solves'],
          'fails', stats['fail'] - before['fail'], 'time %.0f' % (time.time() - t0), flush=True)
print('total', stats, 'time %.0f s' % (time.time() - t0))
