"""E-H (agent cap2): EXACT capture test (LP) for the Hopf chord field at squared radius r.
Chords x = c*i*u + u/2, y = c*i*u - u/2 (u in S^3, i = left multiplication by the quaternion i), c = sqrt(r - 1/4):
every chord has length 1, both endpoints on the sphere |x| = sqrt(r), midpoints satisfy Lemma M (|m(u)-m(v)| = c|u-v| <= |u-v|/2).
Cell k of the rotated fan W = V Q^T is bad iff some u != 0 has M_x u and M_y u in cell k: an LP feasibility test
(maximise t subject to <M_x u, w_k - w_j> >= t, <M_y u, w_k - w_j> >= t, |u_i| <= 1); t > 1e-9 => full-dimensional cone of
captured directions (a.e. rotation: captured iff t > 0). Monte Carlo over Haar rotations only (each rotation decided exactly).
Usage: uv run --no-project --with numpy --with scipy python hopf_lp.py NROT SEED r1 r2 ...
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.optimize import linprog

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B4 = U5[:, :4]
V = (E5 @ B4) / np.linalg.norm(E5 @ B4, axis=1, keepdims=True)
# left multiplication by i on quaternions (a,b,c,d) -> (-b, a, -d, c)
IL = np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], dtype=float)


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def cell_bad(W: np.ndarray, k: int, Mx: np.ndarray, My: np.ndarray) -> bool:
    rows = []
    for j in range(5):
        if j == k:
            continue
        d = W[k] - W[j]
        rows.append(d @ Mx)
        rows.append(d @ My)
    A = np.array(rows)  # 8 x 4 ; want A u >= t
    # variables (u0..u3, t); maximise t  <=> minimise -t ; constraints -A u + t <= 0
    A_ub = np.hstack([-A, np.ones((8, 1))])
    b_ub = np.zeros(8)
    bounds = [(-1, 1)] * 4 + [(None, 1)]
    res = linprog(np.array([0, 0, 0, 0, -1.0]), A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"LP status {res.status}: {res.message}")
    return bool(-res.fun > 1e-9)


def main() -> None:
    nrot = int(sys.argv[1])
    seed = int(sys.argv[2])
    for rs in sys.argv[3:]:
        r = float(rs)
        c = np.sqrt(r - 0.25)
        Mx = c * IL + 0.5 * np.eye(4)
        My = c * IL - 0.5 * np.eye(4)
        rng = np.random.default_rng(seed)
        tot = 0
        anyb = 0
        for _ in range(nrot):
            Q = haar(rng)
            W = V @ Q.T
            nb = sum(cell_bad(W, k, Mx, My) for k in range(5))
            tot += nb
            anyb += nb > 0
        e = tot / nrot
        print(f"r = {r:.5f} (c = {c:.5f}): E_1 = {e:.4f}  P(some bad) = {anyb/nrot:.4f}  ({nrot} rotations)", flush=True)


if __name__ == "__main__":
    main()
