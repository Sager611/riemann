#!/usr/bin/env python3
"""snap7 plus_socp: lam+ (best homothety onto a facet, Lemma SNAP+ of SNAP7.md §6) as a convex programme, for random configurations of
row m (contacts p_1..p_m on S(0, R) in V = R^{m-1}, 0 interior, edges <= 1; free perpendicular direction, n >= m).
Exact reformulation: U(q) := max_{x in Omega}|x - q|^2 = min_{mu in simplex, nu >= 0} B(q; mu, nu) (weak duality always; strong duality by
Slater), B = |q|^2 + mu_0 R^2 + (1 - mu_0)(1 - R^2) + nu_0 R^2 + (sum_i nu_i)(1 - R^2) + |sum_i (mu_i + nu_i) p_i - q|^2 / (sum nu).
Constraints for (lam, c): B(q_0) <= R_F^2/lam^2, q_0 = (o_F - c)/lam;  B(q_p) <= 1/lam^2, q_p = (p - c)/lam, p in F.
For fixed lam this is jointly convex in (c, mu^j, nu^j) (quad-over-lin): an SOCP; feasibility is monotone in lam (bisection).
Any feasible (lam, c, mu, nu) is a certificate (weak duality). NUMERICAL (solver tolerance; rig_top.py makes single cases exact).
Usage: plus_socp.py m r NCONF NOISE SEED [regular]"""
import sys, json, time, numpy as np
import cvxpy as cp
m, r, NC, NOISE, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
REGULAR = len(sys.argv) > 6
rng = np.random.default_rng(seed); R = np.sqrt(r); D = m - 1
E = np.eye(m) - 1.0 / m; U_, s_, Vt_ = np.linalg.svd(E); REG = U_[:, :m - 1] * s_[:m - 1]; REG /= np.linalg.norm(REG, axis=1)[:, None]
def bary(P):
    return np.linalg.solve(np.vstack([P.T, np.ones(m)]), np.r_[np.zeros(D), 1.0])
def sample_conf():
    while True:
        Q, _ = np.linalg.qr(rng.normal(size=(D, D)))
        P = REG @ Q.T + (0 if REGULAR else NOISE) * rng.normal(size=(m, D)); P *= R / np.linalg.norm(P, axis=1)[:, None]
        if max(np.linalg.norm(P[i] - P[j]) for i in range(m) for j in range(i + 1, m)) > 1 + 1e-12: continue
        lamb = bary(P)
        if lamb.min() <= 0: continue
        return P, lamb
def facet_data(P, j):
    F = np.delete(P, j, axis=0); A = (F[1:] - F[0]).T
    coef = np.linalg.lstsq(A, -F[0], rcond=None)[0]; oF = F[0] + A @ coef
    mu = np.linalg.lstsq(np.vstack([F.T, np.ones(m - 1)]), np.r_[oF, 1.0], rcond=None)[0]
    return F, oF, mu
def build(P, F, oF, RF2):
    c = cp.Variable(D); il = cp.Parameter(nonneg=True); il2 = cp.Parameter(nonneg=True)    # 1/lam, 1/lam^2
    cons = []; targets = [(oF, RF2)] + [(p, 1.0) for p in F]
    for a, rho2 in targets:
        mu = cp.Variable(m + 1, nonneg=True); nu = cp.Variable(m + 1, nonneg=True)
        q = (a - c) * il
        w = P.T @ (mu[1:] + nu[1:])
        N = cp.sum(nu)
        B = cp.sum_squares(q) + mu[0] * r + (1 - mu[0]) * (1 - r) + nu[0] * r + cp.sum(nu[1:]) * (1 - r) + cp.quad_over_lin(w - q, N)
        cons += [cp.sum(mu) == 1, B <= rho2 * il2]
    prob = cp.Problem(cp.Minimize(0), cons)
    return prob, il, il2
def feasible(prob, il, il2, lam):
    il.value = 1 / lam; il2.value = 1 / lam ** 2
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        return False
    return prob.status == cp.OPTIMAL
def lam_plus(P, F, oF):
    d = np.linalg.norm(oF); RF2 = r - d * d
    t = d + np.sqrt(1 - RF2); eps = (d + R - np.sqrt(RF2)) / (R + t); lam0 = 1 - eps
    prob, il, il2 = build(P, F, oF, RF2)
    lo, hi = lam0 * 0.999, 1.0
    ok0 = feasible(prob, il, il2, lo)
    for _ in range(22):
        mid = (lo + hi) / 2
        if feasible(prob, il, il2, mid): lo = mid
        else: hi = mid
    return float(d), float(lam0), float(lo), ok0
t00 = time.time(); out = []
for it in range(NC):
    P, lamb = sample_conf()
    fac = []
    for j in range(m):
        F, oF, mu = facet_data(P, j)
        if mu.min() > 1e-9: fac.append((np.linalg.norm(oF), j))
    fac.sort(); res = []
    for d, j in fac[:2]:
        F, oF, mu = facet_data(P, j); res.append(lam_plus(P, F, oF))
    best = max(x[2] for x in res)
    rec = {'m': m, 'r': r, 'it': it, 'lam_min_weight': round(float(lamb.min()), 4), 'min_edge': round(float(min(np.linalg.norm(P[i] - P[k]) for i in range(m) for k in range(i + 1, m))), 4),
           'facets': [[round(a, 5), round(b, 5), round(c, 5), bool(ok)] for a, b, c, ok in res], 'lam_plus': round(best, 5), 'sec': round(time.time() - t00, 1)}
    out.append(rec); print(json.dumps(rec)); sys.stdout.flush()
print(json.dumps({'summary': True, 'm': m, 'r': r, 'n': len(out), 'min_lam_plus': min(o['lam_plus'] for o in out)}))
