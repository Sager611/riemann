"""snaptest.py — numerical sanity test of Lemma SNAP on random admissible finite sets (agent low5)."""
import numpy as np, sys, math, itertools
sys.path.insert(0, '.')
from bulkmap import sample_configs, dist_boundary
rng = np.random.default_rng(7)
worst = -1
for r in (0.3, 1/3, 0.36, 0.375):
    R = math.sqrt(r)
    for P in sample_configs(r, 40, rng):
        # random admissible points: inside Omega5, keep diameter <= 1 greedily
        K = list(P)
        Z = rng.normal(size=(3000, 4)); Z *= (R * rng.uniform(0, 1, 3000) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
        for z in Z:
            if all(np.sum((z - k) ** 2) <= 1 for k in K): K.append(z)
            if len(K) > 60: break
        K = np.array(K)
        d, F = dist_boundary(P)
        if d ** 2 >= r - 0.25: continue
        X = P[list(F)]; k = len(F)
        M = np.vstack([np.hstack([2 * X @ X.T, np.ones((k, 1))]), np.r_[np.ones(k), 0]])
        mu = np.linalg.solve(M, np.r_[np.zeros(k), 1.0])[:k]; oF = mu @ X
        e = -oF / d; Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); eps = (d + R - Rp) / (R + t)
        z = -t * e; S = z + (1 - eps) * (K - z)
        Kp = np.vstack([S, X])
        D = np.sqrt(((Kp[:, None] - Kp[None]) ** 2).sum(2)).max()
        rad = np.sqrt(((Kp - oF) ** 2).sum(1)).max()
        worst = max(worst, D - 1, rad - Rp)
        assert D <= 1 + 1e-12 and rad <= Rp + 1e-12 and mu.min() >= -1e-12, (D, rad, Rp)
print('SNAP numerical test passed; worst excess', worst)
for r in (0.3, 1/3, 0.35, 0.375, 0.3795, 0.4):
    R = math.sqrt(r); d = R / 4; Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); eps = (d + R - Rp) / (R + t)
    print(f"r={r:.4f} d_max=R/4={d:.4f} eps*={eps:.4f} -> Open5 at this r follows from 3/4-contact margin T0 < {1 - eps:.4f} (r_J >= {r - d*d:.4f})")
