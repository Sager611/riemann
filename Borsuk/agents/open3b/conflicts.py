"""conflicts.py - classify conflict pairs (x non-far in W-sector p, y far) with |x - y| >= T over Omega_3 (open3b)."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(1)
psi0, T = float(sys.argv[1]), float(sys.argv[2])
def sample(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X = d * (c3b.R * rng.uniform(0, 1, n) ** 0.25)[:, None]; X = np.vstack([X, d[: n // 2] * c3b.R])
    return X[np.all(c3b.dist2(X, c3b.P) <= 1, 1)]
S = sample(200000)
a = S[:, :2]; b = S[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])); be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
inp = np.abs((om - 90 + 180) % 360 - 180) <= 60
Xn = S[inp & (psi < psi0)]; Yf = S[psi >= psi0]
Xn = Xn[rng.choice(len(Xn), min(4000, len(Xn)), replace=False)]; Yf = Yf[rng.choice(len(Yf), min(6000, len(Yf)), replace=False)]
D = np.sqrt(c3b.dist2(Xn, Yf)); I, J = np.nonzero(D >= T)
print('conflict pairs', len(I), 'of', D.size)
x = Xn[I]; y = Yf[J]
dxp = np.linalg.norm(x - c3b.P[0], axis=1); xb = np.linalg.norm(x[:, 2:], axis=1); xa = np.linalg.norm(x[:, :2], axis=1)
ya = np.linalg.norm(y[:, :2], axis=1); yb = np.linalg.norm(y[:, 2:], axis=1)
cosb = np.sum(x[:, 2:] * y[:, 2:], 1) / np.maximum(1e-12, xb * yb)
yom = np.degrees(np.arctan2(y[:, 1], y[:, 0]))
print('x: dist to p percentiles', np.round(np.percentile(dxp, [0, 10, 50, 90, 100]), 3))
print('x: |b| percentiles', np.round(np.percentile(xb, [0, 10, 50, 90, 100]), 3))
print('y: |a| percentiles', np.round(np.percentile(ya, [0, 10, 50, 90, 100]), 3), ' |b|', np.round(np.percentile(yb, [0, 10, 50, 90, 100]), 3))
print('angle(b_x, b_y) percentiles', np.round(np.degrees(np.arccos(np.clip(np.percentile(cosb, [100, 90, 50, 10, 0]), -1, 1))), 1))
print('y W-angle histogram (30deg bins from 0)', np.histogram(yom % 360, bins=12, range=(0, 360))[0])
# also partners of p (|y - p| >= T): fraction
dyp = np.linalg.norm(y - c3b.P[0], axis=1)
print('fraction of conflicting y that are near-partners of p (|y-p|>=T):', np.mean(dyp >= T).round(3), ' |y-p| percentiles', np.round(np.percentile(dyp, [0, 10, 50, 90, 100]), 3))

