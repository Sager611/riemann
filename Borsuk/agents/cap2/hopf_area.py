"""Hopf barrier, deterministic quadrature (agent cap2).
For a rotation Q(v) = p v q~ (unit quaternions), the left-i Hopf chord family (x, y) = (c i u + u/2, c i u - u/2) is mapped to
the left-iota family with iota = p i p~ (uniform on S^2 when p is Haar); right factors fix every left family. The regular
simplex fan is invariant under a reflection (odd permutation of its vertices), so O(4) gives the same fans as SO(4). Hence
  E_1(Hopf_r) = sum_k area(Om_k)/(4 pi),  P(some cell bad) = area(U_k Om_k)/(4 pi),
  Om_k = {iota in S^2 : some u has x = c iota u + u/2 and y = c iota u - u/2 in the FIXED closed cell k}.
Membership by the LP of hopf_lp.py (full-dimensional cone of captured u). Equal-area grid: z = cos(polar) uniform,
phi uniform (cell centres).  Usage: uv run --no-project --with numpy --with scipy python hopf_area.py NZ NPHI r1 r2 ...
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.optimize import linprog

V = np.zeros((5, 4))
V[0] = [1, 0, 0, 0]
T3 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
for k in range(4):
    V[k + 1, 0] = -0.25
    V[k + 1, 1:] = np.sqrt(15) / 4 * T3[k]
assert np.allclose(V @ V.T, 1.25 * np.eye(5) - 0.25)


def qmul_left(a: np.ndarray) -> np.ndarray:
    """matrix of v -> a v (quaternion product, a = (a0,a1,a2,a3))."""
    a0, a1, a2, a3 = a
    return np.array([[a0, -a1, -a2, -a3], [a1, a0, -a3, a2], [a2, a3, a0, -a1], [a3, -a2, a1, a0]])


def captured(iota: np.ndarray, k: int, c: float) -> bool:
    L = qmul_left(np.array([0.0, *iota]))
    Mx = c * L + 0.5 * np.eye(4)
    My = c * L - 0.5 * np.eye(4)
    rows = []
    for j in range(5):
        if j == k:
            continue
        d = V[k] - V[j]
        rows.append(d @ Mx)
        rows.append(d @ My)
    A = np.array(rows)
    res = linprog(np.array([0, 0, 0, 0, -1.0]), A_ub=np.hstack([-A, np.ones((8, 1))]), b_ub=np.zeros(8),
                  bounds=[(-1, 1)] * 4 + [(None, 1)], method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return bool(-res.fun > 1e-9)


def main() -> None:
    nz, nphi = int(sys.argv[1]), int(sys.argv[2])
    zs = -1 + (np.arange(nz) + 0.5) * 2 / nz
    phis = (np.arange(nphi) + 0.5) * 2 * np.pi / nphi
    for rs in sys.argv[3:]:
        r = float(rs)
        c = np.sqrt(r - 0.25)
        cnt = np.zeros(5)
        anyc = 0
        for z in zs:
            s = np.sqrt(1 - z * z)
            for ph in phis:
                io = np.array([s * np.cos(ph), s * np.sin(ph), z])
                hit = [captured(io, k, c) for k in range(5)]
                cnt += hit
                anyc += any(hit)
        n = nz * nphi
        print(f"r = {r:.5f}: area fractions per cell {np.round(cnt / n, 4).tolist()}  E_1 = {cnt.sum() / n:.4f}  "
              f"P(some bad) = {anyc / n:.4f}  (grid {nz}x{nphi})", flush=True)


if __name__ == "__main__":
    main()
