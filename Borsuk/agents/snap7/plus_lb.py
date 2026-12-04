#!/usr/bin/env python3
"""snap7 plus_lb: LOWER bounds lam_lb <= lam+ (best homothety onto the nearest facet) for random fat configurations of row m (m <= 7),
via an explicit feasible homothety: for fixed lam, minimise over c in span Delta the max violation of
 (i)  lam^2 * U(q_i(c)) <= R_F^2,  q_i = o - (c - o_F)/lam      (sigma(x) = c + lam (x - o), o = 0)
 (ii) lam^2 * U(q_p(c)) <= 1,      q_p = o + (p - c)/lam, p in F,
where U(q) = max_{y in proj Omega} min_j L_j(y) >= max_{x in Omega} |x - q|^2 (concave programme; SLSQP). Feasibility is monotone in lam
(bisection). NUMERICAL (solver tolerance); exactness would need rig_top-style certificates. Same configuration generator as plus_rand.py.
Usage: plus_lb.py m r NCONF NOISE SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
m, r, NC, NOISE, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); R = np.sqrt(r); D = m - 1
E = np.eye(m) - 1.0 / m; U_, s_, Vt_ = np.linalg.svd(E); REG = U_[:, :m - 1] * s_[:m - 1]; REG /= np.linalg.norm(REG, axis=1)[:, None]
def bary(P):
    A = np.vstack([P.T, np.ones(m)]); return np.linalg.solve(A, np.r_[np.zeros(D), 1.0])
def sample_conf():
    while True:
        Q, _ = np.linalg.qr(rng.normal(size=(D, D)))
        P = REG @ Q.T + NOISE * rng.normal(size=(m, D)); P *= R / np.linalg.norm(P, axis=1)[:, None]
        if max(np.linalg.norm(P[i] - P[j]) for i in range(m) for j in range(i + 1, m)) > 1: continue
        lamb = bary(P)
        if lamb.min() <= 0: continue
        return P, lamb
def make_U(P):
    def U(q):
        def negf(z): return -z[-1]
        cons = [{'type': 'ineq', 'fun': lambda z: R * R + q @ q - 2 * z[:-1] @ q - z[-1]},
                {'type': 'ineq', 'fun': lambda z: 1 + q @ q - R * R + 2 * (P - q) @ z[:-1] - z[-1]},
                {'type': 'ineq', 'fun': lambda z: R * R - z[:-1] @ z[:-1]},
                {'type': 'ineq', 'fun': lambda z: 1 - ((P - z[:-1]) ** 2).sum(1)}]
        best = -np.inf; nq = max(np.linalg.norm(q), 1e-9)
        for y0 in [np.zeros(D), -0.6 * R * q / nq]:
            res = minimize(negf, np.r_[y0, 0.0], constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
            y = res.x[:-1]
            if R * R - y @ y >= -1e-10 and (1 - ((P - y) ** 2).sum(1)).min() >= -1e-10:
                best = max(best, min(R * R + q @ q - 2 * y @ q, (1 + q @ q - R * R + 2 * (P - q) @ y).min()))
        return best
    return U
def lam_lb(P, F, oF, RF2):
    U = make_U(P)
    def viol(c, lam):
        v = lam * lam * U(-(c - oF) / lam) - RF2
        for p in F: v = max(v, lam * lam * U((p - c) / lam) - 1)
        return v
    c = oF.copy(); lo, hi = 0.5, 1.0
    for _ in range(14):
        lam = (lo + hi) / 2
        res = minimize(lambda z: viol(z, lam), c, method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-10, 'maxiter': 400})
        if res.fun <= 0: lo, c = lam, res.x
        else: hi = lam
    return lo, c
out = []
for it in range(NC):
    P, lamb = sample_conf()
    best = None
    for j in range(m):
        F = np.delete(P, j, axis=0); A = (F[1:] - F[0]).T
        coef = np.linalg.lstsq(A, -F[0], rcond=None)[0]; oF = F[0] + A @ coef
        muF = np.linalg.lstsq(np.vstack([F.T, np.ones(m - 1)]), np.r_[oF, 1.0], rcond=None)[0]
        if muF.min() <= 1e-9: continue
        d = np.linalg.norm(oF)
        if best is None or d < best[0]: best = (d, j, F, oF)
    d, j, F, oF = best; RF2 = r - d * d
    lb, c = lam_lb(P, F, oF, RF2)
    t = d + np.sqrt(1 - RF2); eps = (d + R - np.sqrt(RF2)) / (R + t)
    rec = {'r': r, 'it': it, 'lam_min_weight': round(float(lamb.min()), 4), 'd_nearest': round(float(d), 5), 'RF2': round(float(RF2), 5),
           'snap': round(float(1 - eps), 5), 'lam_lb_nearest_facet': round(lb, 5)}
    out.append(rec); print(json.dumps(rec)); sys.stdout.flush()
print(json.dumps({'summary': True, 'min_lam_lb': min(o['lam_lb_nearest_facet'] for o in out)}))
