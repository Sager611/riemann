import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
rng = np.random.default_rng(0)
def sample_omega(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X = d * (c3b.R * rng.uniform(0, 1, n) ** 0.25)[:, None]
    X = np.vstack([X, d[: n // 3] * c3b.R])
    ok = np.all(c3b.dist2(X, c3b.P) <= 1, 1)
    return X[ok]
def feats(X):
    a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])); be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    return psi, om, be
def in_region(w, kind, psi0, th0, th1, wsec=None):
    a = w[:2]; b = w[2:]; psi = np.degrees(np.arctan2(np.linalg.norm(b), np.linalg.norm(a))); om = np.degrees(np.arctan2(a[1], a[0])); be = np.degrees(np.arctan2(b[1], b[0])) % 360
    pen = 0.0
    if kind == 'far':
        pen += max(0, psi0 - psi) + max(0, (be - th0) % 360 - (th1 - th0))
    else:  # contact class: nonfar in wsec, or far in [th0, th1) in wsec
        dw = abs((om - wsec + 180) % 360 - 180); pen += max(0, dw - 60)
        if psi > psi0: pen += max(0, (be - th0) % 360 - (th1 - th0))
    return pen
def refine(x, y, kind, psi0, th0, th1, wsec=None):
    def f(z):
        pen = 0
        for w in (z[:4], z[4:]):
            pen += 1e4 * max(0, w @ w - 1/3) + 1e4 * np.sum(np.maximum(0, np.sum((w - c3b.P) ** 2, 1) - 1)) + 10 * in_region(w, kind, psi0, th0, th1, wsec)
        return -np.sum((z[:4] - z[4:]) ** 2) + pen
    res = minimize(f, np.r_[x, y], method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-11, 'fatol': 1e-13})
    return np.sqrt(max(0, -res.fun)), res.x
S = sample_omega(120000); psi, om, be = feats(S)
for psi0 in [30, 35, 40, 45]:
    for th in [90, 105, 120, 135]:
        m = (psi >= psi0) & (be <= th)
        Y = S[m];
        if len(Y) > 2500: Y = Y[rng.choice(len(Y), 2500, replace=False)]
        D2 = c3b.dist2(Y); i, j = np.unravel_index(np.argmax(D2), D2.shape)
        d, z = refine(Y[i], Y[j], 'far', psi0, 0, th)
        print(f'far sector psi0={psi0} width={th}: sample {np.sqrt(D2[i,j]):.4f} refined {d:.4f}', flush=True)
    # contact class for W-sector 90 (p) with third sector [240, 360)
    for th0 in [240, 225, 210]:
        dw = np.abs((om - 90 + 180) % 360 - 180)
        m = (dw <= 60) & ((psi <= psi0) | (be >= th0))
        Y = S[m]
        if len(Y) > 2500: Y = Y[rng.choice(len(Y), 2500, replace=False)]
        D2 = c3b.dist2(Y); i, j = np.unravel_index(np.argmax(D2), D2.shape)
        d, z = refine(Y[i], Y[j], 'contact', psi0, th0, 360, 90)
        print(f'  contact class psi0={psi0} third=[{th0},360): sample {np.sqrt(D2[i,j]):.4f} refined {d:.4f} pts {np.round(z[:4],3)} {np.round(z[4:],3)}', flush=True)

