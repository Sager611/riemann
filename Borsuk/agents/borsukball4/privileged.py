"""Falsification at regular r: S3-symmetric cover, one privileged contact."""

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.spatial import HalfspaceIntersection

A = NDArray[np.float64]
# Free z0=x0, z1,z2 are gaps of the other three coordinates.
X = np.array(
    [
        [1.0, -1 / 3, -1 / 3, -1 / 3, 0.0],
        [0.0, 2 / 3, -1 / 3, -1 / 3, 0.0],
        [0.0, 1 / 3, 1 / 3, -2 / 3, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ]
)
G = X @ X.T
REV = [[0, 3, 2, 1, 4], [0, 3, 2, 1, 4], [0, 1, 3, 2, 4]]
INSIDE = [
    np.array([0.0, 0.03, 0.03, -0.40]),
    np.array([0.25, 0.04, 0.05, 0.1]),
    np.array([-0.10, 0.19, 0.04, 0.1]),
]


class Model:
    def __init__(self, r: float):
        self.r = r
        self.f = np.array(
            [
                [0, 0, 0, 0, -r],
                [*list(-2 * np.sqrt(4 * r / 3) * X[:, 0]), r - 1],
                [*list(-2 * np.sqrt(4 * r / 3) * X[:, 3]), r - 1],
            ]
        )
        self.h = np.vstack(
            (np.c_[-np.eye(4), [-1.0, 0.0, 0.0, -1.0]], np.c_[np.eye(4), [-1.0, -1.0, -1.0, -0.5]])
        )
        self.cuts = []

    def solve(self, k: int, t: A, tol: float = 1.0e-5, trace: bool = False) -> float:
        interface = np.r_[-t[:3], 1.0, -t[3]]
        if k:
            horiz = np.r_[X[:, 1] - X[:, 0], -t[4]]
            horiz[3] -= t[5]
            extra = [-interface, (3 - 2 * k) * horiz]
        else:
            extra = [interface]
        for it in range(100):
            planes = np.vstack((self.h, *extra, *self.cuts))
            if np.max(planes[:, :4] @ INSIDE[k] + planes[:, 4]) >= 0:
                return 1.5
            z = HalfspaceIntersection(planes, INSIDE[k]).intersections
            h = z @ X
            q = (h * h).sum(1)
            dist = q[:, None] + q - 2 * h[:, REV[k]] @ h.T
            a, b = np.unravel_index(dist.argmax(), dist.shape)
            worst = np.sqrt(dist[a, b])
            changed = False
            for y in z[[a, b]]:
                vals = self.f[:, :4] @ y + self.f[:, 4] + y @ G @ y
                if vals.max() > tol:
                    index = vals.argmax()
                    self.cuts.append(np.r_[2 * G @ y, -y @ G @ y] + self.f[index])
                    changed = True
            if not changed:
                break
        if trace:
            print(k, round(worst, 7), len(z), len(self.cuts), z[[a, b]].round(5).tolist())
        return float(worst)

    def test(self, t: A, tol: float = 1.0e-5, trace: bool = False) -> float:
        return max(self.solve(k, t, tol, trace) for k in (0, 1, 2))


def improve(r: float, n: int = 150) -> None:
    base = np.array([-0.01, 0.0, 0.0, -0.222, 0.002, -0.018])
    f = Model(r)

    def score(y: A) -> float:
        return f.test(base + 0.03 * y, 2.0e-5)

    fit = minimize(
        score,
        np.zeros(6),
        method="Nelder-Mead",
        options={
            "initial_simplex": np.vstack((np.zeros(6), np.eye(6) * 0.25)),
            "maxiter": n,
            "xatol": 0.0001,
            "fatol": 0.000001,
        },
    )
    t = base + 0.03 * fit.x
    print(r, Model(r).test(t, 2e-6, True), t, flush=True)


if __name__ == "__main__":
    for r in [0.355, 0.35, 0.34]:
        improve(r)
