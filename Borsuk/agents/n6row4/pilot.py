"""Numerical falsifier search for the specified three-centre witness."""
# ruff: noqa: INP001

from sys import stdout

import numpy as np
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]


def longest(u: FloatArray, normals: FloatArray) -> float:
    """Maximal radius of tangent strip intersection, via its vertices."""
    margins = normals @ u
    if min(margins) < 0:
        return 0.0
    limit = 0.0
    for first, second, other in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        matrix = np.array([u, normals[first], normals[second]])
        for sign in (-1, 1):
            rhs = np.array([0.0, margins[first], sign * margins[second]])
            try:
                v = np.linalg.solve(matrix, rhs)
            except np.linalg.LinAlgError:
                continue
            if abs(normals[other] @ v) <= margins[other] + 1e-12:
                limit = max(limit, float(np.linalg.norm(v)))
    return limit


def _main() -> None:
    sites = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    cones = [sites[j] - np.delete(sites, j, axis=0) for j in range(1, 4)]
    rng = np.random.default_rng(105)
    best = float("inf")
    for index in range(8192):
        frame, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        u, v = frame[:, 0], frame[:, 1]
        centres = np.array([u, (-u + np.sqrt(3) * v) / 2, (-u - np.sqrt(3) * v) / 2])
        value = max(longest(centre, cone) for centre in centres for cone in cones)
        if value < best:
            best = value
            stdout.write(f"{index} {best}\n")
        if value < 10 / 33:
            stdout.write(f"SURVIVES (numerical)\n{u}\n{v}\n")
            return
    stdout.write("No survivor found (numerical)\n")


if __name__ == "__main__":
    _main()
