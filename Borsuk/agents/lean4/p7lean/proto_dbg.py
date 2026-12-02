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


def leaf_bound(k, s, c, sig, m):
    """Q-rule: coordinates j with nu_j >= sig*sum_i |Tf[j,i]| are masked (nu_j(d) = nu_j0 -+ (d - d0)_j)."""
    nu1, th1, nu2, th2 = m
    Th1, Th2 = th1.sum(), th2.sum()
    if Th1 <= 0 or Th2 <= 0:
        return np.inf
    v0 = full(k, s, c)
    d0 = T @ v0
    Tf = np.delete(T, k, axis=1)
    rad = sig * np.abs(Tf).sum(axis=1)
    P1 = np.where(nu1 >= rad + MASKTH, 0.0, 1.0)
    P2 = np.where(nu2 >= rad + MASKTH, 0.0, 1.0)
    w1 = d0 + nu1 - 2 * th1
    w2 = -d0 + nu2 - 2 * th2
    worst = -np.inf
    for E in Vs:
        eps = np.diag(E)
        n = np.sqrt(d0 @ E @ d0)
        A = w1 @ E @ w1 / (4 * Th1) + eps @ w1 / 2 + Th1 + w2 @ E @ w2 / (4 * Th2) + eps @ w2 / 2 + Th2 - n
        g = P1 * (E @ w1 / (2 * Th1) + eps / 2) - P2 * (E @ w2 / (2 * Th2) + eps / 2) - E @ d0 / n
        Q = (P1[:, None] * E * P1[None, :]) / (4 * Th1) + (P2[:, None] * E * P2[None, :]) / (4 * Th2)
        b = np.abs(Tf.T @ g).sum() * sig
        C = np.abs(Tf.T @ Q @ Tf).sum() * sig * sig
        worst = max(worst, A + b + C)
    return worst


stats = {'leaves': 0, 'solves': 0, 'fail': 0, 'inherit': 0}


def rec(k, s, c, sig, m_parent, depth):
    if m_parent is not None and leaf_bound(k, s, c, sig, m_parent) <= -ETA:
        stats['leaves'] += 1
        stats['inherit'] += 1
        return
    m, val = solve(T @ full(k, s, c))
    stats['solves'] += 1
    if leaf_bound(k, s, c, sig, m) <= -ETA:
        stats['leaves'] += 1
        return
    if sig <= MINSIG:
        stats['fail'] += 1
        print('FAIL', k, s, c, sig, val, flush=True)
        return
    h = sig / 2
    for sg in itertools.product((-1, 1), repeat=3):
        rec(k, s, tuple(c[i] + sg[i] * h for i in range(3)), h, m, depth + 1)


if len(sys.argv) > 5:
    k, s = 0, 1
    c = (0.9921875, 0.4921875, 0.4140625)
    sig = 0.0078125
    d0 = T @ full(k, s, c)
    m, val = solve(d0)
    np.set_printoptions(precision=5, suppress=False, linewidth=150)
    print('d0', d0, 'val', val)
    print('nu+', m[0], 'th+', m[1], 'Th+', m[1].sum())
    print('nu-', m[2], 'th-', m[3], 'Th-', m[3].sum())
    Tf = np.delete(T, k, axis=1)
    print('rad', sig * np.abs(Tf).sum(axis=1))
    nu1, th1, nu2, th2 = m
    Th1, Th2 = th1.sum(), th2.sum()
    w1 = d0 + nu1 - 2 * th1
    w2 = -d0 + nu2 - 2 * th2
    print('w+', w1, 'w-', w2)
    sys.exit()
