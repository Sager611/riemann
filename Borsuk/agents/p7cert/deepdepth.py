"""Depth of the region not covered by Lemma R + T4h (agent p7cert).  For fixed r, maximise t subject to: five contacts on S(0, sqrt r),
pairwise <= 1, o = 0 = sum lam p (lam > 0), lam_a >= t*LS and lam_a |p_a - p_b| >= t*CS for all ordered pairs.
t* < 1  <=>  every R5 configuration at this r is covered by Lemma R (cases (i)/(ii)).  Numerical.  Usage: deepdepth.py R NSTART SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
r, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); R = np.sqrt(r); rng = np.random.default_rng(seed)
LS, CS = 183/2000, 13/256; iu = np.triu_indices(5, 1)
def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25]
def eqf(z):
    P, lam, t = unpack(z); return np.r_[np.sum(P**2, 1) - r, lam @ P, lam.sum() - 1]
def ineqf(z):
    P, lam, t = unpack(z); D2 = np.sum((P[:, None] - P[None])**2, 2); d = np.sqrt(np.maximum(D2[iu], 1e-14))
    return np.r_[1 - D2[iu], lam - t * LS, lam[iu[0]] * d - t * CS, lam[iu[1]] * d - t * CS, lam - 1e-5]
E5 = np.eye(5) - 1 / 5; _U, _s, _ = np.linalg.svd(E5); B0 = _U[:, :4] * _s[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
best = (-1, None)
for st in range(NS):
    for _ in range(5000):
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4))); P = B0 + rng.uniform(0, 0.4) * rng.normal(size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1)[:, None] @ Q.T
        if np.max(np.sum((P[:, None] - P[None])**2, 2)) > 1.02: continue
        A = np.vstack([P.T, np.ones(5)])
        try: lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
        except np.linalg.LinAlgError: continue
        if np.all(lam > 0): break
    else: continue
    z0 = np.r_[P.ravel(), lam, 0.5]
    res = minimize(lambda z: -z[25], z0, constraints=[{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-12})
    z = res.x
    viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    if viol < 1e-8 and z[25] > best[0]: best = (z[25], z.copy())
P, lam, t = unpack(best[1]); ed = np.sqrt(np.sum((P[:, None] - P[None])**2, 2))[iu]
print(json.dumps({'r': r, 'tstar': round(float(t), 5), 'lam': [round(float(v), 4) for v in lam], 'edges': [round(float(v), 4) for v in ed]}))
