#!/usr/bin/env python3
"""Numerical sanity checks for Lemma R (notes/p21_cp2_ballhull.md):
(a) max_u |z - uu*|^2 = |z|^2 - 2 lambda_min(z) + 1 = max_k |lambda - e_k|^2  (so the ball hull of CP^2 is spec^-1(Reuleaux));
(b) the body W_R = spec^-1(R) has width sqrt2 in random directions (support function via spectra);
(c) diametral pairs of W_R: a random arc point z is at distance sqrt2 exactly from the pure state of its lambda_min eigenvector only."""
import numpy as np
rng = np.random.default_rng(1)
def rand_u(k):
    v = rng.normal(size=(k, 3)) + 1j * rng.normal(size=(k, 3)); return v / np.linalg.norm(v, axis=1)[:, None]
def herm_from(lam):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))); return (q * lam) @ q.conj().T, q
E = np.eye(3)
worst = 0
for t in range(2000):
    lam = rng.normal(size=3) * 0.5; lam += (1 - lam.sum()) / 3
    z, q = herm_from(lam)
    U = rand_u(4000); d2 = np.linalg.norm(z) ** 2 - 2 * np.einsum('ki,ij,kj->k', U.conj(), z, U).real + 1
    lhs = np.linalg.norm(z) ** 2 - 2 * lam.min() + 1; rhs = max(np.sum((lam - E[k]) ** 2) for k in range(3))
    assert abs(lhs - rhs) < 1e-12 and d2.max() <= lhs + 1e-12; worst = max(worst, lhs - d2.max())
print('(a) ok, sampled max within', worst, 'of the formula')
# Reuleaux triangle R: boundary arcs; support function in the plane
th = np.linspace(0, 1, 20001)
def arc(k):   # arc opposite e_k: points at distance sqrt2 from e_k between the other two vertices
    i, j = [m for m in range(3) if m != k]
    a = E[i] - E[k]; b = E[j] - E[k]; ang = np.arccos(a @ b / 2)
    a1 = a / np.sqrt(2); b1 = b - (b @ a1) * a1; b1 /= np.linalg.norm(b1)
    return E[k] + np.sqrt(2) * (np.cos(th * ang)[:, None] * a1 + np.sin(th * ang)[:, None] * b1)
Rb = np.vstack([arc(0), arc(1), arc(2)])
assert np.allclose(Rb.sum(1), 1)
mx = 0
for t in range(3000):
    mu = rng.normal(size=3); mu -= mu.mean(); mu /= np.linalg.norm(mu)
    w = (Rb @ mu).max() + (Rb @ -mu).max(); mx = max(mx, abs(w - np.sqrt(2)))
print('(b) width of R minus sqrt2, max over 3000 directions:', mx)
cnt = 0
for t in range(300):
    lam = Rb[rng.integers(len(Rb))]
    if np.min(np.abs(lam - E).sum(1)) < 1e-3 or abs(np.sort(lam)[1] - np.sort(lam)[2]) < 1e-6: continue
    z, q = herm_from(lam); kmin = np.argmin(lam); u = q[:, kmin]
    U = np.vstack([rand_u(3000), u[None, :]])
    d2 = np.linalg.norm(z) ** 2 - 2 * np.einsum('ki,ij,kj->k', U.conj(), z, U).real + 1
    assert abs(d2[-1] - 2) < 1e-9 and d2[:-1].max() < 2 - 1e-6; cnt += 1
print('(c) ok on', cnt, 'arc points: distance sqrt2 only to the lambda_min eigenvector state')
