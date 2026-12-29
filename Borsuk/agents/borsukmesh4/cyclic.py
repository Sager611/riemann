"""Numerical search for a smaller cyclic obstruction near its endpoint."""

from fractions import Fraction as Q

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from rigid import ROOT, fixed

A = NDArray[np.float64]


def start(k: int) -> A:
    z = np.loadtxt(ROOT / "polygon24.txt") * 1e-9
    n = 3 * k + 1
    w = np.linspace(0, len(z), n, endpoint=False)
    v = np.vstack((z, z[0]))
    return np.r_[
        np.array([np.interp(w, np.arange(len(v)), v[:, j]) for j in (0, 1)]).T.ravel(), 0.42
    ]


def fit(k: int, tol: float = 1e-7) -> None:
    n = 3 * k + 1
    i, j = np.where(np.triu(np.ones((n, n)), k) - np.triu(np.ones((n, n)), n - k + 1))
    idx = np.arange(n)

    def data(x: A) -> tuple[A, A]:
        xy = x[:-1].reshape(n, 2)
        a = x[-1]
        h2 = 0.75 - a * a
        z2 = 0.75 - (xy * xy).sum(1)
        z = np.sqrt(np.maximum(z2, 1.0e-10))
        ax = abs(xy[:, 0])
        c = 0.25 + a * ax
        inside = h2 * z2 - c * c
        d = xy[i] - xy[j]
        dz = z[i] - z[j]
        dist = (d * d).sum(1) + dz**2 - 1.0
        val = np.r_[inside, dist]
        grad = np.zeros((n + len(i), 2 * n + 1))
        grad[idx, 2 * idx] = -2 * (h2 * xy[:, 0] + c * a * np.sign(xy[:, 0]))
        grad[idx, 2 * idx + 1] = -2 * h2 * xy[:, 1]
        grad[idx, -1] = -2 * (a * z2 + c * ax)
        rows = np.arange(len(i)) + n
        for u in range(2):
            grad[rows, 2 * i + u] = 2 * (d[:, u] - dz * xy[i, u] / z[i])
            grad[rows, 2 * j + u] = 2 * (-d[:, u] + dz * xy[j, u] / z[j])
        return val, grad

    init = start(k)
    x = minimize(
        lambda v: -v[-1],
        init,
        jac=lambda v: np.r_[np.zeros(2 * n), -1.0],
        method="SLSQP",
        bounds=[(-0.65, 0.65), (-0.5, 0.84)] * n + [(0.32, 0.48)],
        constraints={
            "type": "ineq",
            "fun": lambda v: data(v)[0] - tol,
            "jac": lambda v: data(v)[1],
        },
        options={"ftol": 1e-10, "maxiter": 250},
    )
    a = x.x[-1]
    r = 0.25 + 0.0625 / (0.75 - a * a)
    print(k, n, x.success, round(r, 9), round(data(x.x)[0].min(), 9), x.nit, flush=True)
    if data(x.x)[0].min() > tol * 0.5:
        unit = 10**9
        pts = np.rint(x.x[:-1].reshape(n, 2) * unit).astype(np.int64)
        points = [(int(u), 0, int(v)) for u, v in pts]
        s = Q(int(10**7 * r), 10**7)
        delta = 16 * (Q(3, 8) - s) / (1 - 8 * (Q(3, 8) - s))
        adj = fixed(points, unit, delta)
        assert all((adj[int(u)] >> int(v)) & 1 for u, v in zip(i, j, strict=True))
        np.savetxt(ROOT / f"trial{k}.txt", pts, fmt="%i")


if __name__ == "__main__":
    for k in range(3, 25):
        fit(k)
