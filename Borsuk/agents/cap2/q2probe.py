"""Q2 falsification probe (agent cap2): two partial Sigma-spheres with antipodal centres on the circumsphere, r = 0.32.
Sigma(c, A) = {cos(th/2) c + sin(th/2) a : a in A}, A ⊂ c^perp symmetric (a, -a), th = th_r the diametral angle; its antipodal
pairs are unit chords.  Points scaled by R = sqrt r.  Admissibility checked numerically (max pairwise distance <= 1 + 1e-9).
E_1 by exact pair test on the discretised set (lower estimate of the continuous set's E_1), 1,500 Haar rotations.
Usage: uv run --no-project --with numpy python q2probe.py
"""
from __future__ import annotations

import numpy as np

r = 0.32
R = np.sqrt(r)
th = np.arccos(1 - 1 / (2 * r))
E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
V = (E5 @ U5[:, :4]) / np.linalg.norm(E5 @ U5[:, :4], axis=1, keepdims=True)
rng = np.random.default_rng(5)
QS = []
for _ in range(1500):
    z = rng.normal(size=(4, 4))
    q, rr = np.linalg.qr(z)
    QS.append(q * np.sign(np.diag(rr)))


def fib(n: int) -> np.ndarray:
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    gold = np.pi * (1 + 5 ** 0.5)
    return np.stack([np.cos(gold * i) * np.sin(phi), np.sin(gold * i) * np.sin(phi), np.cos(phi)], 1)


_h = fib(3000)
_h = _h[_h[:, 2] > 0] if False else _h
S2H = _h[(_h[:, 2] > 0) | ((_h[:, 2] == 0) & (_h[:, 1] > 0))]
S2 = np.concatenate([S2H, -S2H])  # exactly antipodally symmetric: point i and i + len(S2H) are antipodes


def sigma(c4: np.ndarray, frame: np.ndarray, mask) -> tuple[np.ndarray, np.ndarray]:
    """returns (points, antipodal pair index array) for Sigma(c, A); mask must be symmetric on S2."""
    h = len(S2H)
    keep = mask(S2H) & mask(-S2H)
    A = np.concatenate([S2H[keep], -S2H[keep]])
    a4 = A @ frame
    X = R * (np.cos(th / 2) * c4[None] + np.sin(th / 2) * a4)
    k = int(keep.sum())
    pairs = np.stack([np.arange(k), np.arange(k) + k], 1)
    return X, pairs


def maxdist(X: np.ndarray) -> float:
    m = 0.0
    for s0 in range(0, len(X), 400):
        D2 = ((X[s0:s0 + 400, None] - X[None]) ** 2).sum(-1)
        m = max(m, float(D2.max()))
    return float(np.sqrt(m))


def e1(XP) -> tuple[float, float, int]:
    X, P = XP
    maxd = maxdist(X)
    I, J = P[:, 0], P[:, 1]
    tot = 0
    for Q in QS:
        cl = np.argmax(X @ (V @ Q.T).T, 1)
        same = cl[I] == cl[J]
        tot += len(set(cl[I][same].tolist()))
    return tot / len(QS), maxd, len(I)


e0 = np.array([1.0, 0, 0, 0])
F = np.array([[0, 1.0, 0, 0], [0, 0, 1.0, 0], [0, 0, 0, 1.0]])
n = np.array([0, 0, 1.0])
full = lambda P: np.ones(len(P), bool)
print(f"r = {r}, th_r = {np.degrees(th):.3f} deg", flush=True)
print("full Sigma(e0):", e1(sigma(e0, F, full)), flush=True)
for gam, bet in [(13, 13), (20, 6), (6, 20), (0.5, 25.5), (25.5, 0.5)]:
    band = lambda P, g=gam: np.abs(P @ n) <= np.sin(np.radians(g))
    caps = lambda P, b=bet: np.abs(P @ n) >= np.cos(np.radians(b))
    X1, P1 = sigma(e0, F, band)
    X2, P2 = sigma(-e0, F, caps)
    E, md, npairs = e1((np.concatenate([X1, X2]), np.concatenate([P1, P2 + len(X1)])))
    E1a = e1((X1, P1))[0]
    E2a = e1((X2, P2))[0]
    print(f"band {gam} deg + caps {bet} deg: E1 = {E:.4f} (parts {E1a:.4f} + {E2a:.4f}), maxdist = {md:.6f}, pairs {npairs}", flush=True)
