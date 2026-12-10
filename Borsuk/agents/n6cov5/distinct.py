"""Numerical scalar relaxation of the remaining distinct-contact triangle."""

from argparse import ArgumentParser

import numpy as np
from aggregate import margins
from probe import Array
from scipy.optimize import Bounds, minimize


def f(v: Array) -> Array:
    return (1 + 4 * v - 2 * v * v) / 6


def constraints(v: Array) -> Array:
    q, r, d, w = v[:12].reshape(4, 3)
    planar, m, slack = v[12:]  # planar sum, axial sum, common slack on unit budgets
    s = -q[2]
    p = q[0] + q[1]
    dxy = d[0] + d[1]
    d2 = d.sum()
    eh = 2 * (s * q[:2] + r[2] * r[:2])
    f_h = f(d[2] + d[:2])
    xy = r[0] ** 2 + r[1] ** 2 - planar**2 - 2 * q[0] * q[1]
    sum_lo = max(float(f_h.sum()), 0.5 + dxy + 2 * d[2] - 2 * w[2] * m)
    h_profile = 0.25 - 2 * d[2] - 2 * d[2] * d[2]
    eq_lens = 0.375 - d + 0.341448 - 0.451 * w + 0.878 * q
    # In the last estimate use the other end of the axial lender coordinate
    # interval when q<0. Only a conservative radius incompatibility test.
    eq_lens = np.where(q >= 0, eq_lens, eq_lens + (0.878 - 0.884) * (-q))
    return np.r_[
        margins(v[:12], tied=True),
        1 - eq_lens,
        q[2] ** 2 + r[2] ** 2 - h_profile,
        r[0] + r[1] - planar,
        planar**2 - (r[0] ** 2 + r[1] ** 2 - r[0] * r[1]),
        w[0] + w[1] - m,
        m - abs(w[0] - w[1]),
        eh - f_h - slack,
        2 * (s * p + r[2] * planar) - sum_lo - slack,
        xy - max(-4 * d[0] * d[1], dxy + 0.25 - 2 * w[0] * w[1]) - slack,
        xy
        + 2 * (s * p + r[2] * planar)
        - (0.5 + 2 * (d2 + d[2]) / 3 - 4 * d2 * d2 / 3)
        - slack,
        3 * (0.125 - d2) - (p - s) ** 2 - (planar - r[2]) ** 2 - (m - w[2]) ** 2,
    ]


def eq(v: Array) -> Array:
    q, r, d, w = v[:12].reshape(4, 3)
    planar, m = v[12:14]
    return np.r_[
        0.375 - q * q - r * r - d - w * w,
        0.5 - 2 * (d[0] + d[1]) - (q[0] + q[1]) ** 2 - planar**2 - m * m,
    ]


def search(starts: int) -> None:
    best = -10.0
    rng = np.random.default_rng(548212)
    for _ in range(starts):
        p0 = np.r_[
            rng.uniform(0.12, 0.34, 2),
            -0.36,
            [0.4, 0.4, 0.08],
            [0.025] * 3,
            [0.22, 0.22, 0.30],
            0.45,
            0.15,
            -0.3,
        ]
        fit = minimize(
            lambda p: -p[-1],
            p0,
            method="SLSQP",
            bounds=Bounds(
                [-0.354, -0.354, -0.613] + [0] * 11 + [-1],
                [0.57, 0.57, 0]
                + [0.62] * 3
                + [0.113] * 3
                + [0.62] * 3
                + [0.71, 0.71, 1],
            ),
            constraints=(
                {"type": "ineq", "fun": constraints},
                {"type": "eq", "fun": eq},
            ),
            options={"maxiter": 110, "ftol": 1e-9},
        )
        if (
            float(fit.x[-1]) > best
            and np.min(constraints(fit.x)) >= -1e-7
            and np.max(np.abs(eq(fit.x))) < 1e-7
        ):
            best = float(fit.x[-1])
            print("distinct slack", best, fit.x, flush=True)


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--starts", type=int, default=6)
    search(p.parse_args().starts)
