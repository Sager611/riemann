#!/usr/bin/env python3
"""snap7 plus_adv: adversarial descent for the worst row-m configuration of SNAP+: minimise over contact configurations P (m points on
S(0, R) in R^{m-1}, 0 interior, edges <= 1) the value lam*(P) := max over facets F with o_F in relint F of lam+(P, F) (plus_socp.py's
convex programme). Nelder-Mead over unconstrained perturbations (projected to the sphere; infeasible P get +1). NUMERICAL.
Usage: plus_adv.py m r NSTART SEED"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
_args = list(sys.argv); sys.argv = sys.argv[:1] + ['4', '0.3', '0', '0', '0']
exec(open(__file__.replace('plus_adv.py', 'plus_socp.py')).read().split('t00 = time.time()')[0])
m, r, NS, seed = int(_args[1]), float(_args[2]), int(_args[3]), int(_args[4])
R = np.sqrt(r); D = m - 1; rng = np.random.default_rng(seed)
E = np.eye(m) - 1.0 / m; U_, s_, Vt_ = np.linalg.svd(E); REG = U_[:, :m - 1] * s_[:m - 1]; REG /= np.linalg.norm(REG, axis=1)[:, None]
def lam_star(P):
    lamb = bary(P)
    if lamb.min() <= 1e-6 or max(np.linalg.norm(P[i] - P[j]) for i in range(m) for j in range(i + 1, m)) > 1: return 1.0 + 1.0
    best = 0.0
    for j in range(m):
        F, oF, mu = facet_data(P, j)
        if mu.min() > 1e-9: best = max(best, lam_plus(P, F, oF)[2])
    return best
def to_P(z):
    P = z.reshape(m, D); return R * P / np.linalg.norm(P, axis=1)[:, None]
out = []
for s in range(NS):
    Q, _ = np.linalg.qr(rng.normal(size=(D, D))); z0 = (REG @ Q.T + 0.1 * rng.normal(size=(m, D))).ravel()
    while lam_star(to_P(z0)) > 1.5: z0 = (REG @ Q.T + 0.1 * rng.normal(size=(m, D))).ravel()
    t0 = time.time()
    res = minimize(lambda z: lam_star(to_P(z)), z0, method='Nelder-Mead', options={'maxfev': 600, 'xatol': 1e-6, 'fatol': 1e-7, 'adaptive': True})
    P = to_P(res.x); lamb = bary(P)
    rec = {'m': m, 'r': r, 'start': s, 'lam_star_start': round(lam_star(to_P(z0)), 5), 'lam_star_min': round(float(res.fun), 5),
           'min_weight': round(float(lamb.min()), 4), 'edges': sorted(round(float(np.linalg.norm(P[i] - P[j])), 4) for i in range(m) for j in range(i + 1, m)),
           'P': P.round(10).tolist(), 'sec': round(time.time() - t0, 1)}
    out.append(rec); print(json.dumps(rec)); sys.stdout.flush()
print(json.dumps({'summary': True, 'm': m, 'r': r, 'min': min(o['lam_star_min'] for o in out)}))
