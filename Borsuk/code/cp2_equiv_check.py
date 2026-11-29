#!/usr/bin/env python3
"""Numerical check of an H-equivariant 9-cover of CP^2 from cp2_equiv.py (npz): dense random samples z are labelled by
their nearest net point (j,k) -> label k - h_j (H = Z_3^2 projectively, A0 holds (j,h_j)); reports the sampled cell radii
against the stored (inflated) radii and the smallest |<z,w>|^2 over same-label sample pairs.  Usage: cp2_equiv_check.py NPZ M SEED"""
import numpy as np, sys, json
D = np.load(sys.argv[1]); M, seed = int(sys.argv[2]), int(sys.argv[3])
Z, rho, A0 = D['Z'], D['rho'], D['A0']; N = len(Z); infl = float(D['infl'])
h = -np.ones(N // 9, np.int64)
for q in A0:
    j, g = divmod(int(q), 9)
    if h[j] < 0: h[j] = g
assert (h >= 0).all()
rng = np.random.default_rng(seed)
z = rng.normal(size=(M, 3)) + 1j * rng.normal(size=(M, 3)); z /= np.linalg.norm(z, axis=1, keepdims=True); z = z.astype(np.complex64)
Zh = Z.conj().T.astype(np.complex64); near = np.zeros(M, np.int64); dist = np.zeros(M)
for a in range(0, M, 200):
    O = np.abs(z[a:a + 200] @ Zh); j = O.argmax(1); near[a:a + 200] = j; dist[a:a + 200] = np.arccos(np.clip(O[np.arange(len(j)), j].astype(np.float64), 0, 1))
r_s = np.zeros(N); np.maximum.at(r_s, near, dist)
ratio = r_s / (rho / infl)  # sampled radius / original pool estimate
J, K = np.divmod(near, 9); ka, kb = np.divmod(K, 3); ha, hb = np.divmod(h[J], 3); lab = 3 * ((ka - ha) % 3) + (kb - hb) % 3
out = {'M': M, 'N': N, 'infl': infl, 'radius_over_stored_max': round(float((r_s / rho).max()), 4), 'pool_ratio_max': round(float(ratio.max()), 4), 'pool_ratio_p99': round(float(np.quantile(ratio[r_s > 0], 0.99)), 4)}
mins = []
for L in range(9):
    S = z[lab == L]; m = 1.0
    for a in range(0, len(S), 256):
        O = np.abs(S[a:a + 256] @ S.conj().T) ** 2; m = min(m, float(O.min()))
    mins.append(round(m, 5))
out['same_label_min_overlap2'] = mins; out['labels'] = np.bincount(lab, minlength=9).tolist()
print(json.dumps(out), flush=True)
