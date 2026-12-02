"""Falsifier for the 'deep five-contact' reduction lemma (agent p7cert).
Claim tested: five contacts p_0..p_4 on S(o, sqrt r) (o = 0), pairwise <= 1, o = sum lam_a p_a (lam > 0), every facet at distance
>= HSTAR from o  ==>  the power cell of p_0 (weights w_a = BETA*D_a, D_a = sum_b (1 - |p_a - p_b|^2); BETA = 0: contact cells),
intersected with B(o, sqrt r) and the five unit balls, has diameter < 1.
Adversary: multistart SLSQP over (contacts, weights, x, y), maximise |x - y|.  Numerical.
Usage: adv5deep.py R HSTAR BETA NSTART SEED    (HSTAR < 0: deep region = all weights lam_a >= -HSTAR instead of facet distances)"""
import sys, json, numpy as np
from scipy.optimize import minimize
r, HS, BETA, NS, seed = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
R = np.sqrt(r); rng = np.random.default_rng(seed); iu = np.triu_indices(5, 1)
def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33]
def facet_dist(P, lam):
    B = (P[1:] - P[0]).T; Bi = np.linalg.inv(B)          # mu = Bi (x - P0); grad mu_a = Bi[a]
    G = np.vstack([-Bi.sum(0), Bi]); return lam / np.linalg.norm(G, axis=1)
def eqf(z):
    P, lam, x, y = unpack(z); return np.r_[np.sum(P**2, 1) - r, lam @ P, lam.sum() - 1]
def cellc(v, P):
    Dq = np.sum((P[:, None] - P[None])**2, 2); D = np.sum(1 - Dq, 1) - 1.0; w = BETA * D
    return np.array([2 * (P[0] - P[b]) @ v - (w[b] - w[0]) for b in range(1, 5)])
def ineqf(z):
    P, lam, x, y = unpack(z)
    try: fd = facet_dist(P, lam)
    except np.linalg.LinAlgError: fd = np.full(5, -1.0)
    out = [lam - 1e-4, 1 - np.sum((P[:, None] - P[None])**2, 2)[iu], (fd - HS) if HS >= 0 else (lam + HS)]
    for v in (x, y): out += [[r - v @ v], 1 - np.sum((P - v)**2, 1), cellc(v, P)]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])
cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
E5 = np.eye(5) - 1 / 5; _U, _s, _ = np.linalg.svd(E5); B0 = _U[:, :4] * _s[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
def start():
    for _ in range(20000):
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
        P = B0 + rng.uniform(0, 0.35) * rng.normal(size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1)[:, None]; P = P @ Q.T
        if np.max(np.sum((P[:, None] - P[None])**2, 2)) > 1: continue
        A = np.vstack([P.T, np.ones(5)])
        try: lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
        except np.linalg.LinAlgError: continue
        if np.any(lam <= 0): continue
        V = rng.uniform(-R, R, (4000, 4))
        ok = (np.sum(V**2, 1) <= r) & np.all(np.sum((V[:, None] - P[None])**2, 2) <= 1, 1)
        idx = [i for i in np.flatnonzero(ok)[:800] if np.all(cellc(V[i], P) >= 0)]
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        return np.r_[P.ravel(), lam, V[i], V[j]]
    raise RuntimeError('no start')
best = (-1, None)
for st in range(NS):
    try: z0 = start()
    except RuntimeError: continue
    res = minimize(lambda z: -np.sum((unpack(z)[2] - unpack(z)[3])**2), z0, constraints=cons, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
    z = res.x
    try: viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    except Exception: continue
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
if best[1] is None: print(json.dumps({'r': r, 'hstar': HS, 'beta': BETA, 'best': None})); sys.exit()
P, lam, x, y = unpack(best[1])
ed = np.sqrt(np.sum((P[:, None] - P[None])**2, 2))[iu]
print(json.dumps({'r': r, 'hstar': HS, 'beta': BETA, 'best': round(float(best[0]), 5), 'lam': [round(float(v), 4) for v in lam],
                  'facet_dist': [round(float(v), 4) for v in facet_dist(P, lam)], 'edges': [round(float(v), 4) for v in ed]}))
