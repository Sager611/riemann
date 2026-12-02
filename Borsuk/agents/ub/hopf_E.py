"""Hopf chord field (agent ub): chords x,y = (R/2) i u +- u/2, u in S^3 (left multiplication by the quaternion i),
R^2 = 1/3. Satisfies Lemma M (|m(u) - m(v)| = (R/2)|u - v| <= |u - v|/2), all endpoints on the sphere |x| = R, chords of
length 1 at 120 deg — but it is NOT admissible (cross distances up to sqrt(4/3)). Monte Carlo lower estimate of E_1 for the
finite sample of chords. Usage: uv run --no-project --with numpy python hopf_E.py NCHORD NROT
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
    nc = int(sys.argv[1])
    nr = int(sys.argv[2])
    rng = np.random.default_rng(5)
    u = rng.normal(size=(nc, 4))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    iu = np.stack([-u[:, 1], u[:, 0], -u[:, 3], u[:, 2]], 1)
    R = 1 / np.sqrt(3)
    x = (R / 2) * iu + u / 2
    y = (R / 2) * iu - u / 2
    pts = np.concatenate([x, y])
    sub = pts[rng.choice(len(pts), 400, replace=False)]
    D = np.sqrt(np.sum((sub[:, None] - sub[None]) ** 2, -1))
    print(f"|x| in [{np.linalg.norm(x,axis=1).min():.6f},{np.linalg.norm(x,axis=1).max():.6f}], |x-y| = "
          f"{np.linalg.norm(x-y,axis=1).max():.6f}; sample max cross distance {D.max():.4f} (not admissible if > 1)")
    tot = 0
    for _ in range(nr):
        Q = haar(rng)
        W = V @ Q.T
        kx = np.argmax(x @ W.T, 1)
        ky = np.argmax(y @ W.T, 1)
        tot += len(set(kx[kx == ky].tolist()))
    print(f"E_1 (lower estimate, {nc} chords) = {tot / nr:.4f}")


if __name__ == "__main__":
    main()
