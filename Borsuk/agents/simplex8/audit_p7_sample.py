#!/usr/bin/env python3
"""simplex8 audit: INDEPENDENT numerical falsification test of a P7 certificate (own geometry code, scipy solvers).
For sampled 'cert' leaves and random admissible configurations s in each leaf (s_ab = 1 - |p_a - p_b|^2):
 - build p_1..p_5 in R^4 from s (Gram + Cholesky), circumcentre o, weights lam, r = |o - p_1|^2;
   admissible: lam > 0, r >= r0 (all s in [0, DMAX] by construction);
 - D = diam K'_1, K'_1 = {x : |x - p_1| <= |x - p_j| <= 1}, by multistart SLSQP on (x, y) (independent of p7cert);
 - claim checked: D < 1;
 - consistency with the certificate: d* = dual direction of the diametral pair in a-coordinates (a_j = <x - o, p_1 - p_j>),
   rescaled to the certificate's direction cube via T = L^{-T} (E(s_c) = L L'); Phi(d) = h(d) + h(-d) - ||d||_E, with h by
   convex SLSQP; must be <= the leaf's recorded worst accepted patch bound.
Usage: audit_p7_sample.py R0 LEAVES.jsonl NBOX NCONF SEED"""
import sys, json, math, time
import numpy as np
from scipy.optimize import minimize
R0S, LF = sys.argv[1], sys.argv[2]; r0 = float(R0S); NB, NC, SEED = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(SEED)
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def Eof(s):
    q = np.ones((5, 5)); np.fill_diagonal(q, 0)
    for k, (i, j) in enumerate(PAIRS): q[i, j] = q[j, i] = 1 - s[k]
    E = np.array([[(q[0, i] + q[0, j] - q[i, j]) / 2 for j in range(1, 5)] for i in range(1, 5)])
    return E, q
def geometry(s):
    E, q = Eof(s)
    try: L = np.linalg.cholesky(E)
    except np.linalg.LinAlgError: return None
    P = np.vstack([np.zeros(4), L])                     # p_1 = 0, p_j = row of L  (Gram of e_j = E)
    o = np.linalg.solve(2 * L, np.diag(E))              # 2 <o, e_j> = |e_j|^2
    A = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(A, np.r_[o, 1.0])
    r = float(o @ o)
    return P, o, lam, r, E
def cell_cons(P, off):
    sl = slice(off, off + 4)
    return [{'type': 'ineq', 'fun': lambda z, sl=sl: np.array([np.sum((z[sl] - P[j]) ** 2) - np.sum((z[sl] - P[0]) ** 2) for j in range(1, 5)])},
            {'type': 'ineq', 'fun': lambda z, sl=sl: 1 - np.sum((z[sl] - P) ** 2, axis=1)}]
def inside(P, x, tol=1e-9):
    dd = np.sum((x - P) ** 2, axis=1); return dd.max() <= 1 + tol and dd[0] <= dd[1:].min() + tol
def diam(P, o, starts=24):
    cons = cell_cons(P, 0) + cell_cons(P, 4); best = (-1, None)
    for t in range(starts):
        z0 = np.r_[o + rng.normal(size=4) * 0.25, o + rng.normal(size=4) * 0.25]
        r_ = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
        z = r_.x
        if inside(P, z[:4]) and inside(P, z[4:]) and -r_.fun > best[0]: best = (-r_.fun, z)
    return math.sqrt(best[0]), best[1]
def h(P, o, d, x0):
    # max <d, a(x)> over K'_1, a_j(x) = <x - o, p_1 - p_j>  ->  linear in x with coefficient g = sum_j d_j (p_1 - p_j)
    g = sum(d[j - 1] * (P[0] - P[j]) for j in range(1, 5)); cons = cell_cons(P, 0); best = -np.inf
    for st in (x0, o, P[0] * 0.5 + o * 0.5):
        r_ = minimize(lambda x: -(g @ (x - o)), st, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-15})
        if inside(P, r_.x, 1e-9): best = max(best, -r_.fun)
    return best
leaves = [json.loads(l) for l in open(LF)]; cert = [l for l in leaves if l['leaf'] == 'cert']
idx = rng.choice(len(cert), size=min(NB, len(cert)), replace=False)
t0 = time.time(); nb_empty = 0; nadm = 0; maxD = 0; viol_D = 0; viol_bound = 0; maxgap = -np.inf; rows = []
for bi in idx:
    l = cert[bi]; lo = np.array(l['lo']); hi = np.array(l['hi']); worst = float(l['res'].split()[4])
    sc = (lo + hi) / 2; Ec, _ = Eof(sc); Lc = np.linalg.cholesky(Ec); T = np.linalg.inv(Lc).T; Tinv = np.linalg.inv(T)
    # admissible configurations: 4000 corner-biased candidates, keep E > 0, lam > 0, r >= r0; half the picks have the
    # smallest r (largest cells), half are random
    U = rng.random((4000, 10)); U = np.where(U < 0.15, 0.0, np.where(U > 0.85, 1.0, rng.random((4000, 10))))
    Sc = lo + U * (hi - lo); Es = np.array([Eof(x)[0] for x in Sc]); eps = np.diagonal(Es, axis1=1, axis2=2)
    ev = np.linalg.eigvalsh(Es)[:, 0]; good = ev > 1e-9
    lam4 = np.full((len(Sc), 4), -1.0); lam4[good] = np.linalg.solve(Es[good], eps[good][..., None] / 2)[..., 0]
    rr = np.einsum('ni,ni->n', lam4, eps) / 2
    adm = np.flatnonzero(good & (lam4.min(1) > 0) & (1 - lam4.sum(1) > 0) & (rr >= r0))
    pick = []
    if len(adm):
        k1 = max(1, NC // 2); pick = list(adm[np.argsort(rr[adm])][:k1])
        rest = np.setdiff1d(adm, pick); pick += list(rng.choice(rest, size=min(len(rest), NC - k1), replace=False))
    nb_empty += len(pick) == 0
    for ii in pick:
        s = Sc[ii]; g_ = geometry(s)
        if g_ is None: continue
        P, o, lam, r, E = g_
        if lam.min() <= 0 or r < r0: continue
        nadm += 1
        D, z = diam(P, o); maxD = max(maxD, D); viol_D += D >= 1
        x, y = z[:4], z[4:]
        ax = np.array([(x - o) @ (P[0] - P[j]) for j in range(1, 5)]); ay = np.array([(y - o) @ (P[0] - P[j]) for j in range(1, 5)])
        dstar = np.linalg.solve(E, ax - ay)                  # dual direction (E^{-1} (a_x - a_y))
        v = Tinv @ dstar; v /= np.abs(v).max(); d = T @ v
        phi = h(P, o, d, x) + h(P, o, -d, y) - math.sqrt(d @ E @ d)
        gap = phi - worst; maxgap = max(maxgap, gap); viol_bound += gap > 1e-9
        rows.append(dict(r=round(r, 5), D=round(D, 6), phi=round(phi, 6), worst=worst))
print(json.dumps(dict(r0=R0S, boxes=len(idx), boxes_without_admissible_sample=nb_empty, admissible_configs=nadm, max_diam=round(maxD, 6), diam_ge_1=int(viol_D),
                      max_phi_minus_certified_worst=float(maxgap), bound_violations=int(viol_bound), sec=round(time.time() - t0, 1))))
print('closest to 1:', sorted(rows, key=lambda t: -t['D'])[:3])
