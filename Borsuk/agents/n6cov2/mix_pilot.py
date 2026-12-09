#!/usr/bin/env python3
"""Numerical proposal only; not a certificate of ambient compatibility."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from math import sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from unions import LIFTS, H

type Vec = NDArray[np.float64]


def main() -> None:
    h = np.array(H, dtype=np.float64)
    t = sqrt(61 / 242)
    a = (1 + sqrt(4 * t - 224 / 121)) / 2
    points = np.vstack(
        (
            np.hstack((h, np.zeros_like(h))),
            np.hstack((np.zeros_like(h), h)),
            [
                [
                    *(1.1 * (a * h[u] + (1 - a) * h[v])),
                    *(1.1 * (t * h[i] + (1 - t) * h[j])),
                ]
                for (i, j), (u, v) in LIFTS
            ],
        )
    )
    gram_jac = np.einsum("ia,jb->ijab", points, points).reshape(-1, 36)
    norm = np.sum(points * points, axis=1)
    rhs = ((norm[:, None] + norm[None, :] - 8) / 2).ravel()
    ii, jj = np.triu_indices(6)
    jc = np.column_stack((gram_jac, -np.ones(len(rhs))))
    obj = np.zeros(37)
    obj[-1] = -1

    def eq(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        return (m.T @ m - np.eye(6))[ii, jj]

    def eq_jac(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        d = np.zeros((len(ii), 6, 6))
        for k, (i, j) in enumerate(zip(ii, jj, strict=True)):
            d[k, :, i] += m[:, j]
            d[k, :, j] += m[:, i]
        return np.column_stack((d.reshape(len(ii), -1), np.zeros(len(ii))))

    def mix(x: Vec) -> float:
        m = x[:-1].reshape(6, 6)[:3, 3:]
        return float(np.sum(m * m))

    def ineq(x: Vec) -> Vec:
        e = mix(x)
        return np.r_[gram_jac @ x[:-1] - rhs - x[-1], e - 0.25, 2.75 - e]

    def ineq_jac(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        e = np.zeros((6, 6))
        e[:3, 3:] = 2 * m[:3, 3:]
        return np.vstack((jc, np.r_[e.ravel(), 0], np.r_[-e.ravel(), 0]))

    rng = np.random.default_rng(612)
    best = -100.0
    for i in range(16):
        q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
        if i % 2:
            q[:, 0] *= -1
        result = minimize(
            lambda x: obj @ x,
            np.r_[q.ravel(), -1],
            jac=lambda _: obj,
            method="SLSQP",
            constraints=(
                {"type": "eq", "fun": eq, "jac": eq_jac},
                {"type": "ineq", "fun": ineq, "jac": ineq_jac},
            ),
            options={"maxiter": 150, "ftol": 1e-10},
        )
        x = result.x
        e = mix(x)
        orth = float(np.max(np.abs(eq(x))))
        slack = float(np.min(gram_jac @ x[:-1] - rhs))
        if orth < 1e-7 and 0.25 - 1e-7 <= e <= 2.75 + 1e-7:
            best = max(best, slack)
            print(f"{i}: min slack {slack:.7f}; mix {e:.7f}; orth gap {orth:.2g}")
            if slack > 1e-7:
                print(x[:-1].reshape(6, 6).tolist())
                break
        else:
            print(f"{i}: discarded (orth gap {orth:.2g}, mix {e:.7f})")
    print(f"numerical best slack = {best:.8f}")


if __name__ == "__main__":
    main()
