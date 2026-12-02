"""Lenz-arc test sets (agent ub): two orthogonal concentric arcs of radius 1/sqrt2, angular length beta, all cross pairs at
distance exactly 1 (complete bipartite diameter graph). r(beta) = 1/2 - cos^2(beta/2)/4 (r = 1/3 at beta = 70.53 deg,
3/8 at 90 deg). Monte Carlo estimate of E_1 for central simplex fans with apex at the circumcentre c.
Usage: uv run --no-project --with numpy python lenz_E.py BETA_DEG [NROT] [NPTS]
"""
from __future__ import annotations

import sys

import numpy as np

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B4 = U5[:, :4]
V = (E5 @ B4) / np.linalg.norm(E5 @ B4, axis=1, keepdims=True)


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def main() -> None:
    beta = np.radians(float(sys.argv[1]))
    nrot = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    npts = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    a = 1 / np.sqrt(2)
    s = np.linspace(np.pi / 4 - beta / 2, np.pi / 4 + beta / 2, npts)
    A = np.stack([a * np.cos(s), a * np.sin(s), 0 * s, 0 * s], 1)
    Bp = np.stack([0 * s, 0 * s, a * np.cos(s), a * np.sin(s)], 1)
    alpha = np.cos(beta / 2) / 4
    c = np.full(4, alpha)
    r2 = 0.5 - np.cos(beta / 2) ** 2 / 4
    dmax = max(np.max(np.sum((A - c) ** 2, 1)), np.max(np.sum((Bp - c) ** 2, 1)))
    # diameter checks
    dAB = np.sqrt(np.sum((A[:, None] - Bp[None]) ** 2, -1))
    dAA = np.sqrt(np.sum((A[:, None] - A[None]) ** 2, -1))
    print(f"beta={np.degrees(beta):.3f}  r={r2:.6f}  max|x-c|^2={dmax:.6f}  cross dist in [{dAB.min():.9f},{dAB.max():.9f}]  "
          f"max within-arc {dAA.max():.6f}")
    rng = np.random.default_rng(7)
    Xa, Xb = A - c, Bp - c
    tot = 0
    hist = np.zeros(6, int)
    for _ in range(nrot):
        Q = haar(rng)
        W = V @ Q.T  # rows: Q v_k
        ka = np.argmax(Xa @ W.T, 1)
        kb = np.argmax(Xb @ W.T, 1)
        nb = len(set(ka.tolist()) & set(kb.tolist()))
        tot += nb
        hist[nb] += 1
    print(f"E_1 estimate = {tot / nrot:.4f} (+- {np.sqrt(np.sum(hist * (np.arange(6) - tot / nrot) ** 2) / nrot) / np.sqrt(nrot):.4f})"
          f"  P(no bad cell) = {hist[0] / nrot:.4f}  hist={hist.tolist()}")


if __name__ == "__main__":
    main()
