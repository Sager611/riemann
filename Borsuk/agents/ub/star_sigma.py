"""Exact per-rotation tests (agent ub): star capture q*(120) vs Sigma-sphere capture at r = 1/3 (contact star parts).
Star: the cell of p contains a direction at angle >= 120 deg from p  <=>  dist_angle(-p, cell) <= 60 deg.
Sigma: some cell k has 4 facet normals n_j with c_j = <n_j, -p> >= 0 and a unit z ⟂ p with |<n_j, z>| <= c_j/sqrt3 (wedge form).
Usage: uv run --no-project --with numpy --with scipy python star_sigma.py NROT SEED
"""
from __future__ import annotations

import itertools
import sys

import numpy as np
from scipy.optimize import nnls

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B4 = U5[:, :4]
V = (E5 @ B4) / np.linalg.norm(E5 @ B4, axis=1, keepdims=True)
NORMALS = []
GENS = []
for k in range(5):
    idx = [j for j in range(5) if j != k]
    n = np.array([(V[k] - V[j]) / np.linalg.norm(V[k] - V[j]) for j in idx])
    NORMALS.append(n)
    GENS.append(-V[idx])  # generators of cell k: -v_j, j != k


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def star_event(p: np.ndarray) -> bool:
    k = int(np.argmax(V @ p))
    G = GENS[k]  # 4x4 rows generators
    # closest point of cone(G) to -p: NNLS min |G^T s + p|
    s, _ = nnls(G.T, -p)
    w = G.T @ s
    nw = np.linalg.norm(w)
    if nw < 1e-12:
        cosang = max(float(G[i] @ (-p)) for i in range(4))  # all of cell >= 90 deg from -p: best generator
    else:
        cosang = float(w @ (-p)) / nw
    return cosang >= np.cos(np.radians(60.0)) - 1e-12


def sigma_event(p: np.ndarray) -> bool:
    # basis of p-perp
    M = np.linalg.svd(p.reshape(1, 4))[2][1:]  # 3x4 orthonormal rows spanning p-perp
    for k in range(5):
        n = NORMALS[k]
        c = n @ (-p)
        if np.any(c < 0):
            continue
        nt = n @ M.T  # 4x3 projections
        b = c / np.sqrt(3.0)
        best = 0.0
        for tri in itertools.combinations(range(4), 3):
            A = nt[list(tri)]
            if abs(np.linalg.det(A)) < 1e-12:
                continue
            for sg in itertools.product((1, -1), repeat=3):
                z = np.linalg.solve(A, np.array(sg) * b[list(tri)])
                if np.all(np.abs(nt @ z) <= b + 1e-12):
                    best = max(best, float(np.linalg.norm(z)))
        if best >= 1.0 - 1e-12:
            return True
    return False


def main() -> None:
    n = int(sys.argv[1])
    rng = np.random.default_rng(int(sys.argv[2]))
    p0 = np.array([1.0, 0, 0, 0])
    cs = cg = cb = 0
    for _ in range(n):
        Q = haar(rng)
        p = Q.T @ p0  # fan fixed, rotate the set
        a = star_event(p)
        b = sigma_event(p)
        cs += a
        cg += b
        cb += a and b
    print(f"N={n}: star q* = {cs/n:.5f} +- {np.sqrt(cs/n*(1-cs/n)/n):.5f};  Sigma = {cg/n:.5f} +- "
          f"{np.sqrt(cg/n*(1-cg/n)/n):.5f};  both = {cb/n:.5f}")


if __name__ == "__main__":
    main()
