"""six_cone.py - Chalmers-type 6-cone partition at the crux (apex c, directions p,q,r and three Pi directions at 120 deg):
diameter of each cell over Omega_3 (sampled + Nelder-Mead), and of merged cells C_v u T_k (open3b)."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
rng = np.random.default_rng(0)
def sample(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X = d * (c3b.R * rng.uniform(0, 1, n) ** 0.25)[:, None]; X = np.vstack([X, d[: n // 2] * c3b.R])
    return X[np.all(c3b.dist2(X, c3b.P) <= 1, 1)]
def dirs6(alpha=0.0, w=1.0):
    D = [np.r_[c3b.P2[k] / c3b.R, 0, 0] for k in range(3)]
    for k in range(3):
        a = np.radians(alpha + 120 * k); D.append(np.r_[0, 0, np.cos(a), np.sin(a)] * w)
    return np.array(D)
def cell(X, D, c): return np.argmax((X - c) @ D.T, 1)
def celldiam(S, D, c, members):
    cl = cell(S, D, c); m = np.isin(cl, members); Y = S[m]
    if len(Y) > 3000: Y = Y[rng.choice(len(Y), 3000, replace=False)]
    D2 = c3b.dist2(Y); i, j = np.unravel_index(np.argmax(D2), D2.shape)
    def f(z):
        pen = 0
        for x in (z[:4], z[4:]):
            pen += 1e4 * max(0, x @ x - 1/3) + 1e4 * np.sum(np.maximum(0, np.sum((x - c3b.P) ** 2, 1) - 1))
            sc = (x - c) @ D.T; best_member = max(sc[mm] for mm in members); pen += 100 * max(0, sc.max() - best_member)
        return -np.sum((z[:4] - z[4:]) ** 2) + pen
    res = minimize(f, np.r_[Y[i], Y[j]], method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-11, 'fatol': 1e-13})
    return np.sqrt(D2[i, j]), np.sqrt(max(0, -res.fun)), res.x
S = sample(150000)
for w in [1.0, 0.8, 1.2]:
    D = dirs6(0, w); c = np.zeros(4)
    print(f'--- Pi-weight {w}')
    for k in range(6):
        s, d, z = celldiam(S, D, c, [k]); print(f'cell {k}: sample {s:.4f} refined {d:.4f}')
    for v in range(3):
        for t in range(3, 6):
            s, d, z = celldiam(S, D, c, [v, t]); print(f'merge C{v}+T{t-3}: sample {s:.4f} refined {d:.4f}  pair {np.round(z[:4],3)} {np.round(z[4:],3)}')

