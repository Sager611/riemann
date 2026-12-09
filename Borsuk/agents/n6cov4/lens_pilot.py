#!/usr/bin/env python3
"""Numerical proposal for one tilted circle and its compact orthogonal lens."""

import numpy as np
from numpy.typing import NDArray

type Vec = NDArray[np.float64]
H = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)), dtype=float)
ALPHA, HEIGHT, TILT = 3 / 50, 39 / 200, 7 / 23
U = np.array((23, -23, 0), dtype=float) / 68


def rotate(axes: Vec, s: float, v: Vec) -> Vec:
    return ((s * s - v @ v) * axes + 2 * (axes @ v)[..., None] * v +
            2 * s * np.cross(v, axes)) / (s * s + v @ v)


def borrowers(k: int) -> None:
    axes = rotate(H, 20, H[k])
    normals = axes[0] - axes[1:]
    best: tuple[float, int] = (-1, -1)
    for j in range(1300):
        u = rotate(U, 1000, j * H[0])
        gap = min(normals @ (HEIGHT * H[0] + u)).item()
        gap = min(gap, min(normals @ (HEIGHT * H[0] - u)).item())
        best = max(best, (gap, j))
    print(f"borrower k={k} best strict gap, quaternion numerator: {best}")


def lender() -> None:
    k = 1
    axes = rotate(H, 20, H[k])
    normals = axes[k] - np.delete(axes, k, axis=0)
    best: tuple[float, int, int, int] = (-1, -1, -1, -1)
    for i in range(-60, 61):
        for j in range(-60, 61):
            v = np.array((i, j, -i-j), dtype=float) / 1000
            loss = (1 + TILT**(-2)) * float(v @ v)
            for g in range(60, 101, 5):
                gamma = g / 1000
                rad = 0.75 - loss - 3 * (gamma - ALPHA)**2
                if rad < 0:
                    continue
                z = HEIGHT - np.sqrt(rad / 3)
                w, b = gamma * H[0] - v / TILT, z * H[0] + v
                radius = w @ w + b @ b
                margin = min(float(0.375 - radius), float(0.35 - radius),
                             min((H[0] - H[1:]) @ w).item(),
                             min(1 - radius - 0.375 + H @ w / np.sqrt(2)).item(),
                             min(normals @ b).item())
                best = max(best, (margin, i, j, g))
    print(f"lender best joint margin, shift x/y, axial height: {best}")


if __name__ == "__main__":
    borrowers(0)
    borrowers(1)
    lender()
