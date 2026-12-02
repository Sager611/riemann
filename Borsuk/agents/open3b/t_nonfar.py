import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
rng = np.random.default_rng(0)
def sample_omega(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X = d * (c3b.R * rng.uniform(0, 1, n) ** 0.25)[:, None]
    ok = np.all(np.sum((X[:, None] - c3b.P[None]) ** 2, 2) <= 1, 1)
    return X[ok]
def region_mask(X, psi0, sector_center):
    a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0]))
    d = np.abs((om - sector_center + 180) % 360 - 180)
    return (psi <= psi0) & (d <= 60)
S = sample_omega(150000)
for psi0 in [20, 30, 35, 40, 45, 50, 60]:
    Y = S[region_mask(S, psi0, 90)]
    if len(Y) > 2500: Y = Y[rng.choice(len(Y), 2500, replace=False)]
    D2 = c3b.dist2(Y); i, j = np.unravel_index(np.argmax(D2), D2.shape)
    # local refine: maximize |x-y| subject to constraints via penalty
    def f(z):
        x, y = z[:4], z[4:]
        pen = 0
        for w in (x, y):
            pen += max(0, w @ w - 1/3) * 1e4 + np.sum(np.maximum(0, np.sum((w - c3b.P) ** 2, 1) - 1)) * 1e4
            a = w[:2]; b = w[2:]; psi = np.degrees(np.arctan2(np.linalg.norm(b), np.linalg.norm(a))); om = np.degrees(np.arctan2(a[1], a[0]))
            pen += max(0, psi - psi0) * 10 + max(0, abs((om - 90 + 180) % 360 - 180) - 60) * 10
        return -np.sum((x - y) ** 2) + pen
    res = minimize(f, np.r_[Y[i], Y[j]], method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-10, 'fatol': 1e-12})
    print('psi0', psi0, 'sample diam', round(float(np.sqrt(D2[i, j])), 4), 'refined', round(float(np.sqrt(-res.fun)) if res.fun < 0 else -1, 4), 'pts', np.round(Y[i], 3), np.round(Y[j], 3), flush=True)

