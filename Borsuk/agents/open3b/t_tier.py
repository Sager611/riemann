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
def feat1(w):
    a = w[:2]; b = w[2:]; na = np.linalg.norm(a); nb = np.linalg.norm(b)
    return np.degrees(np.arctan2(nb, na)), np.degrees(np.arctan2(a[1], a[0])), np.degrees(np.arctan2(b[1], b[0])) % 360, na
def regpen(w, reg, psi0, da, arc0, arcw):
    psi, om, be, na = feat1(w); pen = 0.0
    dw = abs((om - 90 + 180) % 360 - 180); pen += max(0, dw - 60)
    if reg == 'A': pen += max(0, psi - psi0)
    else:
        pen += max(0, psi0 - psi) + max(0, da - na) * 100 + max(0, (be - arc0) % 360 - arcw)
    return pen
def maxpair(S, regs, psi0, da, arcw):
    masks = []
    psi = np.degrees(np.arctan2(np.linalg.norm(S[:, 2:], axis=1), np.linalg.norm(S[:, :2], axis=1)))
    om = np.degrees(np.arctan2(S[:, 1], S[:, 0])); be = np.degrees(np.arctan2(S[:, 3], S[:, 2])) % 360; na = np.linalg.norm(S[:, :2], axis=1)
    inw = np.abs((om - 90 + 180) % 360 - 180) <= 60
    mA = inw & (psi < psi0); mB = inw & (psi >= psi0) & (na >= da) & (be <= arcw)
    M = {'A': mA, 'B': mB}
    Y1 = S[M[regs[0]]]; Y2 = S[M[regs[1]]]
    if len(Y1) > 2500: Y1 = Y1[rng.choice(len(Y1), 2500, replace=False)]
    if len(Y2) > 2500: Y2 = Y2[rng.choice(len(Y2), 2500, replace=False)]
    if len(Y1) == 0 or len(Y2) == 0: return 0, None
    D2 = c3b.dist2(Y1, Y2); i, j = np.unravel_index(np.argmax(D2), D2.shape)
    def f(z):
        pen = 0
        for w, rg in ((z[:4], regs[0]), (z[4:], regs[1])):
            pen += 1e4 * max(0, w @ w - 1/3) + 1e4 * np.sum(np.maximum(0, np.sum((w - c3b.P) ** 2, 1) - 1)) + 10 * regpen(w, rg, psi0, da, 0, arcw)
        return -np.sum((z[:4] - z[4:]) ** 2) + pen
    best = (-9, None)
    for st in range(3):
        x0 = np.r_[Y1[i], Y2[j]] if st == 0 else np.r_[Y1[rng.integers(len(Y1))], Y2[rng.integers(len(Y2))]]
        res = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 30000, 'xatol': 1e-11, 'fatol': 1e-13})
        if -res.fun > best[0]: best = (-res.fun, res.x)
    return np.sqrt(max(0, best[0])), best[1]
S = sample_omega(150000)
for psi0 in [30, 35, 40]:
    for da in [0.1, 0.15, 0.2]:
        for arcw in [180]:
            dA, _ = maxpair(S, ('A', 'A'), psi0, da, arcw)
            dB, zb = maxpair(S, ('B', 'B'), psi0, da, arcw)
            dC, zc = maxpair(S, ('A', 'B'), psi0, da, arcw)
            print(f'psi0={psi0} da={da} arc={arcw}: nonfar {dA:.4f}  far(|a|>=da, 180arc) {dB:.4f}  cross {dC:.4f}', flush=True)
            if dC > 0.99: print('    cross pair', np.round(zc[:4], 3), np.round(zc[4:], 3))
            if dB > 0.99: print('    far pair', np.round(zb[:4], 3), np.round(zb[4:], 3))

