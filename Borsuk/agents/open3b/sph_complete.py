"""sph_complete.py - greedy SPHERICAL completions (open3b): maximal subsets of S_R ∩ Omega_3 with angular diameter <= 120 deg,
starting from the contacts (+ optional seed); farthest-point insertion from a pool.  Usage: sph_complete.py NPOOL ETA SEED [seed.npy]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
NP, ETA, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed); R = c3b.R
C = rng.normal(size=(NP, 4)); C /= np.linalg.norm(C, axis=1, keepdims=True); C *= R
C = C[np.all(c3b.dist2(C, c3b.P) <= 1, 1)]
X0 = np.load(sys.argv[4])[:, :4] if len(sys.argv) > 4 else c3b.P.copy()
Y = [x for x in X0]
mx = np.sqrt(c3b.dist2(C, X0)).max(1); mn = np.sqrt(c3b.dist2(C, X0)).min(1); alive = mx <= 1 + 1e-12
# random-order insertion biased to spread: farthest from Y among alive
while True:
    idx = np.flatnonzero(alive)
    if len(idx) == 0: break
    k = idx[np.argmax(mn[idx] + 0.05 * rng.uniform(size=len(idx)))]
    if mn[k] < ETA: break
    z = C[k]; Y.append(z); dz = np.sqrt(np.sum((C - z) ** 2, 1)); mx = np.maximum(mx, dz); mn = np.minimum(mn, dz); alive &= mx <= 1 + 1e-12
Y = np.array(Y); print('spherical completion', len(Y), 'points; diam', np.sqrt(c3b.dist2(Y)).max())
np.save(f'Borsuk/agents/open3b/out/sphcomp_s{seed}.npy', Y)

