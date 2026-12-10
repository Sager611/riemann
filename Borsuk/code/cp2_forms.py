#!/usr/bin/env python3
"""Is the projector set of CP^2 (Hermitian, R^8) 9-partitionable?  Cells C_j = argmax_j z* A_j z for 9 Hermitian forms A_j.
Phi = min over orthonormal pairs (z, w) of min_j max(gap_j(z), gap_j(w)), gap_j(z) = max_l z*A_l z - z*A_j z.
Phi > 0 means no closed cell contains an orthogonal pair (a valid 9-part Borsuk partition).  Start: Hesse SIC (Phi = 0)."""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, json
rng = np.random.default_rng(int(sys.argv[1])); iters = int(sys.argv[2]); NP = int(sys.argv[3])
w3 = np.exp(2j * np.pi / 3)
SIC = np.array([[0, 1, -1], [0, 1, -w3], [0, 1, -w3 * w3], [-1, 0, 1], [-w3, 0, 1], [-w3 * w3, 0, 1], [1, -1, 0], [1, -w3, 0], [1, -w3 * w3, 0]], complex) / np.sqrt(2)
def pairs(n):
    z = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3)); z /= np.linalg.norm(z, axis=1, keepdims=True)
    v = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3)); v -= (np.einsum('ij,ij->i', z.conj(), v))[:, None] * z; v /= np.linalg.norm(v, axis=1, keepdims=True)
    return z, v
def forms(Z, A): return np.einsum('ni,jik,nk->nj', Z.conj(), A, Z).real   # (n, 9)
def phi(A, Z, W):
    gz = forms(Z, A); gw = forms(W, A)
    gapz = gz.max(1, keepdims=True) - gz; gapw = gw.max(1, keepdims=True) - gw
    return np.maximum(gapz, gapw).min(1)      # per pair
def herm(B): return (B + np.conj(np.transpose(B, (0, 2, 1)))) / 2
def norm(A): return A / np.linalg.norm(A.reshape(9, -1), axis=1)[:, None, None]
Z, W = pairs(NP)
def refine(A, k=200, steps=60):
    v = phi(A, Z, W); idx = np.argsort(v)[:k]; best = v[idx[0]]
    for i in idx:
        z, w = Z[i].copy(), W[i].copy(); cur = v[i]; s = 0.05
        for t in range(steps):
            zz = z[None] + s * (rng.normal(size=(8, 3)) + 1j * rng.normal(size=(8, 3))); zz /= np.linalg.norm(zz, axis=1, keepdims=True)
            ww = w[None] + s * (rng.normal(size=(8, 3)) + 1j * rng.normal(size=(8, 3)))
            ww -= (np.einsum('ij,ij->i', zz.conj(), ww))[:, None] * zz; ww /= np.linalg.norm(ww, axis=1, keepdims=True)
            pv = phi(A, zz, ww); j = int(pv.argmin())
            if pv[j] < cur: z, w, cur = zz[j], ww[j], pv[j]
            else: s *= 0.85
        best = min(best, cur)
    return best
A0 = np.array([np.outer(p, p.conj()) for p in SIC]); print('SIC phi sampled', round(float(phi(A0, Z, W).min()), 6), 'refined', round(float(refine(A0)), 6), flush=True)
best = None
for start in range(3):
    A = norm(herm(A0 + (0.0 if start == 0 else 0.05) * (rng.normal(size=(9, 3, 3)) + 1j * rng.normal(size=(9, 3, 3)))))
    f = phi(A, Z, W).min(); sig = 0.03
    for it in range(iters):
        B = norm(herm(A + sig * (rng.normal(size=(9, 3, 3)) + 1j * rng.normal(size=(9, 3, 3)))))
        fb = phi(B, Z, W).min()
        if fb > f: A, f = B, fb; sig *= 1.2
        else: sig *= 0.97
        if sig < 1e-5: sig = 0.01
    fr = refine(A)
    print(json.dumps({'start': start, 'sampled_phi': round(float(f), 6), 'refined_phi': round(float(fr), 6)}), flush=True)
    if best is None or fr > best[0]: best = (fr, A)
np.save((_paths_os.path.join(_paths_tmp(), 'cp2_forms.npy')), best[1]); print(json.dumps({'best_refined_phi': round(float(best[0]), 6)}))
