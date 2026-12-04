#!/usr/bin/env python3
"""snap7 plus_rand: barrier screening for SNAP+ (best homothety onto a facet) over random fat configurations of row m (m <= 7).
For a configuration (m contacts on S(o, R) in span Delta = R^{m-1}, o interior, edges <= 1) and a facet F with o_F in relint F, an
UPPER bound lam_ub >= lam+(F) is computed from a finite sample S of Omega = B(o,R) cap_i B(p_i,1) (points x = (y, rho), rho = |w|):
lam_ub = max lam such that some c in span Delta satisfies, for all x in S:
  |c - o_F + lam (y - o)|^2 + lam^2 rho^2 <= R_F^2   and   |p - c - lam (y - o)|^2 + lam^2 rho^2 <= 1  (p in F).
(fewer constraints => larger feasible set => upper bound; monotone in lam). Prints per configuration: d = dist(o, relbd Delta), r_F^2 range,
max over facets of lam_ub. NUMERICAL screening only. Usage: plus_rand.py m r NCONF NOISE SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
m, r, NC, NOISE, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); R = np.sqrt(r); D = m - 1
E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); REG = U[:, :m - 1] * s[:m - 1]; REG /= np.linalg.norm(REG, axis=1)[:, None]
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
def omega_sample(P, N=4000):
    """points of Omega as (y, rho): random in ball (rho from the slack), on spheres S(o,R), S(p_i,1) and their intersections"""
    pts = []
    Y = rng.normal(size=(N, D)); Y *= (R * rng.uniform(0, 1, N) ** (1 / D) / np.linalg.norm(Y, axis=1))[:, None]
    W = np.minimum(R * R - (Y * Y).sum(1), (1 - ((Y[:, None] - P[None]) ** 2).sum(-1)).min(1))
    ok = W >= 0; pts.append(np.c_[Y[ok], np.sqrt(W[ok])]); pts.append(np.c_[Y[ok], np.zeros(ok.sum())])
    # projections towards boundary: maximise rho at random y (already), plus pair-intersections in the y-space with rho = 0
    Z = rng.normal(size=(N, D)); Z *= (R / np.linalg.norm(Z, axis=1))[:, None]
    okz = (((Z[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12).all(1); pts.append(np.c_[Z[okz], np.zeros(okz.sum())])
    for i in range(m):                                 # points on S(p_i, 1) inside the ball and other unit balls
        Z = P[i] + rng.normal(size=(N, D)); Z = P[i] + (Z - P[i]) / np.linalg.norm(Z - P[i], axis=1)[:, None]
        okz = ((Z * Z).sum(1) <= R * R + 1e-12) & (((Z[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12).all(1)
        pts.append(np.c_[Z[okz], np.zeros(okz.sum())])
    pts.append(np.c_[P, np.zeros(m)])
    return np.vstack(pts)
def feasible(lam, S, oF, RF2, F):
    Y, rho = S[:, :D], S[:, D]
    cen = [oF - lam * Y]; rad2 = [RF2 - lam * lam * rho * rho]
    for p in F: cen.append(p - lam * Y); rad2.append(1 - lam * lam * rho * rho)
    cen = np.vstack(cen); rad2 = np.concatenate(rad2)
    if rad2.min() < 0: return False
    f = lambda c: (((c - cen) ** 2).sum(1) - rad2).max()
    best = np.inf; c0s = [oF, oF * 0.9, np.zeros(D)]
    for c0 in c0s:
        res = minimize(lambda z: z[-1], np.r_[c0, f(c0)], method='SLSQP',
                       constraints=[{'type': 'ineq', 'fun': lambda z: z[-1] - (((z[:-1] - cen) ** 2).sum(1) - rad2)}], options={'maxiter': 300})
        best = min(best, f(res.x[:-1]))
        if best <= 0: return True
    return best <= 0
out = []
for it in range(NC):
    P, lamb = sample_conf(); S = omega_sample(P)
    # facet distances
    res_f = []
    for j in range(m):
        F = np.delete(P, j, axis=0); A = (F[1:] - F[0]).T
        coef = np.linalg.lstsq(A, -F[0], rcond=None)[0]; oF = F[0] + A @ coef            # projection of o = 0 onto aff F
        muF = np.linalg.lstsq(np.vstack([F.T, np.ones(m - 1)]), np.r_[oF, 1.0], rcond=None)[0]
        if muF.min() <= 1e-9: continue
        d = np.linalg.norm(oF); RF2 = r - d * d
        lo, hi = 0.5, 1.0
        if not feasible(lo, S, oF, RF2, F): res_f.append((d, RF2, 0.0)); continue
        for _ in range(22):
            mid = (lo + hi) / 2
            if feasible(mid, S, oF, RF2, F): lo = mid
            else: hi = mid
        res_f.append((d, RF2, hi))
    dmin = min(x[0] for x in res_f); best = max(x[2] for x in res_f)
    rec = {'r': r, 'it': it, 'lam_min_weight': round(float(lamb.min()), 4), 'd_relbd': round(float(dmin), 5), 'lam_ub_best_facet': round(best, 5),
           'facets': [[round(float(a), 4), round(float(b), 4), round(c, 4)] for a, b, c in res_f]}
    out.append(rec); print(json.dumps(rec)); sys.stdout.flush()
print(json.dumps({'summary': True, 'min_lam_ub': min(o['lam_ub_best_facet'] for o in out)}))
