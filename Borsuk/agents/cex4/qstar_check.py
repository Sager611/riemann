import numpy as np, sys
from scipy.optimize import nnls
rng = np.random.default_rng(int(sys.argv[2])); N = int(sys.argv[1])
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
ths = np.radians([110, 115, 119.8, 120, 121, 125])
mins = []
for _ in range(N):
    d = rng.normal(size=4); d /= np.linalg.norm(d)
    k = int(np.argmax(V5 @ d)); G = -np.delete(V5, k, 0)        # fixed fan, random direction (Haar-equivalent)
    coef, _r = nnls(G.T, -d); proj = G.T @ coef
    mins.append(-np.linalg.norm(proj) if np.linalg.norm(proj) > 1e-12 else min((G @ d) / np.linalg.norm(G, axis=1)))
mins = np.array(mins)
print('N', N, ' q*(theta):', [(round(float(np.degrees(t)), 1), round(float((mins <= np.cos(t) + 1e-12).mean()), 4)) for t in ths])
