"""Numerical check of the identities used in LAYER.md Lemma D (agent chords4). Not part of the proof.
phi = <m,u> = (3/4) pbar (sigma.p°) + (5/8) sum sigma_k p°_k^2 - (5/4) sum sigma_k p_k mu_k + pbar (sigma.mu)  (sum sigma = 0)
<m, d_sigma> = (5 lam / 8) (sigma.p°),  d_sigma = lam A sigma,  m = A p / 2.
Usage: uv run --no-project --with numpy python check_identity.py
"""
from __future__ import annotations

import numpy as np

rng = np.random.default_rng(1)
G = (5 * np.eye(4) - np.ones((4, 4))) / 4
w, Vv = np.linalg.eigh(G)
A = Vv @ np.diag(np.sqrt(w)) @ Vv.T          # any A with A^T A = G
lam = 1 / np.sqrt(5)
worst = 0.0
worst2 = 0.0
for _ in range(100000):
    sig = rng.permutation(np.array([1.0, 1.0, -1.0, -1.0]))
    mx = rng.random(4) * 0.6
    mn = rng.random(4) * mx * 0.3
    s = np.where(sig > 0, mx, mn)
    t = np.where(sig > 0, mn, mx)
    p = s + t
    q = s - t
    mu = np.minimum(s, t)
    pbar = p.mean()
    po = p - pbar
    x, y = A @ s, A @ t
    m = (x + y) / 2
    u = x - y
    phi = m @ u
    rhs = 0.75 * pbar * (sig @ po) + 0.625 * np.sum(sig * po ** 2) - 1.25 * np.sum(sig * p * mu) + pbar * (sig @ mu)
    worst = max(worst, abs(phi - rhs))
    d = lam * A @ sig
    worst2 = max(worst2, abs(m @ d - 0.625 * lam * (sig @ po)))
print(f"max |phi - identity| = {worst:.3e};  max |<m,d> - (5 lam/8) sigma.p°| = {worst2:.3e}")
