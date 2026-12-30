"""Adaptive support refinement on the continuous ordered-coordinate sector."""

from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.spatial import HalfspaceIntersection

ROOT = Path(__file__).resolve().parent
A = NDArray[np.float64]
X = np.cumsum(np.eye(4) - 0.25, axis=0)[:3]
B = np.vstack((np.c_[X, np.zeros(3)], np.eye(5)[4]))
G = B @ B.T
BASE = np.array([[0.25, 0.25, 0.25, 0.25], [0.25, 0.25, 0.25, -0.75]])
P = [np.array([3, 2, 1, 0, 4]), np.array([0, 3, 2, 1, 4])]


def tangent(w: A, z: A, d: float, e: float) -> A:
    # f(y)=d/2*|u+w|² -d/2*(sum w)² + t² - [is site]
    # At centre use sum_j!=i sign choices at the proposed basepoint.
    # Bound lower by a common quadratic remainder plus 64 affine shifts.
    m = w + z[:3] @ X
    f = d / 2 * ((m @ m) - w.sum() ** 2) + z[3] ** 2 - int(w[3] < 0)
    slope = np.r_[d * X @ m, 2 * z[3]]
    # Each uncertain edge contributes at worst e|m_i m_j|
    # plus e*sum_{i<j}(|m_i h_j|+|m_j h_i|) ≤ 3 e ||m|| ||h||.
    f -= e * (abs(m).sum() ** 2 - m @ m) / 2
    f -= 9 * e * e * (m @ m) / (2 * (d - 3 * e))
    return np.r_[slope, f - z @ slope]


class Fan:
    def __init__(self, d: float, e: float):
        self.d = d
        self.e = e
        self.ts = np.diag([np.sqrt(d / 2)] * 4 + [1.0])
        self.Y = B @ self.ts
        self.cuts = []
        self.h = np.vstack((np.c_[-np.eye(4), np.zeros(4)], np.c_[np.eye(4), -np.full(4, 2.0)]))
        self.h[3, 4] = -1.0
        self.h[7, 4] = -0.5
        self.recipes = []

    def solve(self, k: int, t: A, tol: float = 1e-5, trace: bool = False) -> float:
        inside = np.array([0.05, 0.05, 0.05, -0.4 if not k else 0.1])
        for it in range(90):
            planes = np.vstack((self.h, (1 - 2 * k) * np.r_[-t[:3], 1.0, -t[3]], *self.cuts))
            z = HalfspaceIntersection(planes, inside).intersections
            h = z @ self.Y
            q = (h * h).sum(1)
            dist = q[:, None] + q - 2 * h[:, P[k]] @ h.T
            if self.e:
                # The exact norm-squared envelope is symmetric and convex,
                # maximized at reverse free order by majorization.
                diff = h[:, None, P[k][:4]] - h[None, :, :4]
                dist += self.e / self.d * (np.abs(diff).sum(2) ** 2 - (diff * diff).sum(2))
            a, b = np.unravel_index(dist.argmax(), dist.shape)
            worst = np.sqrt(dist[a, b])
            changed = False
            for y in z[[a, b]]:
                rows = np.array([tangent(w, y, self.d, self.e) for w in BASE])
                vals = rows[:, :4] @ y + rows[:, 4]
                if vals.max() > tol:
                    index = vals.argmax()
                    self.recipes.append((int(index), *map(float, y)))
                    self.cuts.append(rows[index])
                    changed = True
            if not changed:
                break
        if trace:
            print(k, round(worst, 7), len(z), len(self.cuts), z[[a, b]].round(5).tolist())
        return float(worst)

    def test(self, t: A, tol: float = 1.0e-5, trace: bool = False) -> float:
        return max(self.solve(k, t, tol, trace) for k in (0, 1))


def improve(d: float, e: float, n: int = 80, trace: bool = False) -> tuple[float, A]:
    base = np.array([0.0, 0.0, 0.0, -0.215])
    f = Fan(d, e)

    def score(y: A) -> float:
        return f.test(base + 0.03 * y, 5.0e-5)

    fit = minimize(
        score,
        np.zeros(4),
        method="Nelder-Mead",
        options={
            "initial_simplex": np.vstack((np.zeros(4), np.eye(4) * 0.25)),
            "maxiter": n,
            "xatol": 0.0001,
            "fatol": 0.000001,
        },
    )
    t = base + 0.03 * fit.x
    return Fan(d, e).test(t, 2e-6, trace), t


if __name__ == "__main__":
    for r in [0.320, 0.335, 0.345, 0.35, 0.357, 0.36, 0.3625]:
        d = r * 8 / 3
        v, t = improve(d, 0.0, trace=True)
        print(r, round(v, 8), t.round(6).tolist(), flush=True)
