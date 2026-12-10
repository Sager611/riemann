"""Numerical feasibility pilot for the two exact eight-vertex templates."""

# ruff: noqa: INP001
from itertools import combinations
from sys import stdout

import numpy as np
import numpy.typing as npt
from scipy.optimize import least_squares

Array = npt.NDArray[np.float64]
T2 = 0.999**2
EDGES = np.array([(i, j + 4) for i in range(4) for j in range(4) if i != j])
ALL = np.array(list(combinations(range(11), 2)))


def _rays(degrees: Array) -> Array:
    radians = np.deg2rad(degrees)
    return np.column_stack((np.cos(radians), np.sin(radians)))


def _geom(q: Array) -> Array:
    radius, gap_ab, gap_bc, small = q[:4]
    beta = np.array([0.0, small, small + 120, 240])
    alpha = beta + q[4:8]
    transverse = _rays(np.r_[alpha, beta]) * q[8:16, None]
    cr = _rays(np.array([gap_ab, 0.0, -gap_bc])) * radius
    return np.r_[np.c_[q[16:].reshape(8, 2), transverse], np.c_[cr, np.zeros((3, 2))]]


def _margins(q: Array, owners: npt.NDArray[np.int_]) -> Array:
    p = _geom(q)
    radius, gap_ab, gap_bc, small = q[:4]
    d = q[4:8]
    gap = np.array([small, 120, 120 - small, 120])
    far = np.sum((p[EDGES[:, 0]] - p[EDGES[:, 1]]) ** 2, axis=1)
    ds = np.sum((p[ALL[:, 0]] - p[ALL[:, 1]]) ** 2, axis=1)
    own = p[:8, :2] @ p[8:, :2].T
    contact = np.array([gap_ab, gap_bc, 360 - gap_ab - gap_bc])
    return np.r_[
        far - T2,
        1 - ds,
        radius**2 - np.sum(p[:8] ** 2, axis=1),
        (own[np.arange(8), owners, None] - own).ravel(),
        (180 - contact) / 100,
        (gap - 60 - d) / 100,
        (d + np.roll(gap, 1) - 60) / 100,
        (small + d[1] - d[0] - 120) / 100,
        (120 - small + d[3] - d[2] - 120) / 100,
    ]


def _violations(q: Array, owners: npt.NDArray[np.int_]) -> Array:
    return np.minimum(0, _margins(q, owners))


def main() -> None:
    """One start per shape and radius slice; negative fit proves nothing."""
    for three in (False, True):
        owner = np.array([0, 0, 2 if three else 0, 2 if three else 0, 1, 1, 1, 1])
        for lo, hi in ((0.3092, 0.322), (0.322, 0.329), (0.329, 0.3323)):
            lower = np.r_[lo**0.5, 90, 90, 0.1, [-60] * 4, [0.25] * 8, [-0.52] * 16]
            upper = np.r_[hi**0.5, 148, 148, 60, [60] * 4, [0.577] * 8, [0.52] * 16]
            w = _rays(np.array([150, 0, -150], dtype=np.float64))[owner] * 0.44
            q = np.r_[((lo + hi) / 2) ** 0.5, 120, 120, 59, -32, 32, -32, 32]
            q = np.clip(np.r_[q, [0.27] * 8, w.ravel()], lower + 1e-6, upper - 1e-6)
            fit = least_squares(
                _violations,
                q,
                args=(owner,),
                bounds=(lower, upper),
                max_nfev=50,
                ftol=1e-9,
                gtol=1e-9,
            )
            data = fit.x
            gaps = _margins(data, owner)
            stdout.write(f"{three} {lo} {hi} min margin {np.min(gaps):+.7f}\n")
            stdout.write(f"{np.round(data[:16], 5)}\n{np.round(gaps[:12], 5)}\n")
            stdout.flush()


if __name__ == "__main__":
    main()
