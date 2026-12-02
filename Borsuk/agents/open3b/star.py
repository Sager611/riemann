"""star.py - 'contact star' sets (open3b): X = contacts + dense sample of Sigma_k = {x on the circumsphere : |x - p_k| = 1, x in Omega_3}
(the 2-sphere opposite p_k: a on the edge [p_l, p_m], b on the circle |b| = sqrt(R^2 - |a|^2)).  Sigma_k has diameter exactly 1.
Also combinations: Sigma_0 plus the admissible part of Sigma_1, etc.  Saves sets; E[#bad cells] via rot_measure.py."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(0); R = c3b.R; P = c3b.P
def sigma(k, n):
    l, m = [j for j in range(3) if j != k]
    s = rng.uniform(0, 1, n); a = s[:, None] * P[l, :2] + (1 - s)[:, None] * P[m, :2]
    rho = np.sqrt(np.maximum(R * R - np.sum(a * a, 1), 0)); phi = rng.uniform(0, 2 * np.pi, n)
    return np.c_[a, rho * np.cos(phi), rho * np.sin(phi)]
S0 = sigma(0, 1500); X = np.vstack([P, S0]); print('Sigma_0 star: admissible', c3b.admissible(X, 1e-9), 'diam', np.sqrt(c3b.dist2(X)).max())
np.save('Borsuk/agents/open3b/out/star0.npy', X)
# add greedily the admissible part of Sigma_1 and Sigma_2
for k in (1, 2):
    S = sigma(k, 3000); keep = []
    for z in S:
        if np.all(np.sum((X - z) ** 2, 1) <= 1 + 1e-12): X = np.vstack([X, z])
np.save('Borsuk/agents/open3b/out/star012.npy', X); print('star012 n', len(X), 'admissible', c3b.admissible(X, 1e-9))

