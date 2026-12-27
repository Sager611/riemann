"""Numerical pilot only: least worst cell among listed homogeneous ordered fans."""

import json
from fractions import Fraction
from itertools import combinations, permutations
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
B = np.eye(4) - 0.25
ORD = np.array(list(permutations(range(4))))
ROOT = Path(__file__).resolve().parent
SCORES = np.array(
    [
        [0.44, 0.37, 0.20],
        [0.45, 0.445, 0.245],
        [0.43, 0.34, 0.18],
        [0.42, 0.30, 0.15],
        [0.39, 0.26, 0.13],
        [0.38, 0.22, 0.11],
        [0.44, 0.40, 0.22],
        [0.42, 0.32, 0.16],
    ]
)


def inputs() -> list[tuple[str, A]]:
    cases: list[tuple[str, A]] = []
    for r in [0.31, 0.3333, 0.35, 0.36, 0.3655]:
        for tag, h in [("regular", sqrt(r) / 4), ("light", 0.025)]:
            p = np.column_stack((sqrt(4 * (r - h * h) / 3) * B, -h * np.ones(4)))
            cases.append((tag, np.vstack((p, [0, 0, 0, 0, sqrt(r)]))))
        if r < 0.35:
            continue
        h = 0.038
        g = 1 - 2 * r
        mu = g / 2 + h * h / (g + 2 * h * h)
        nu = (1 - 2 * mu - g) / 2
        d = g / nu - 1
        c, k = 1 / sqrt(8 + 4 * d), sqrt(1 - d) / 2
        base = np.array([[1, 0, 0, -1], [0, 1, -1, 0], [1, -1, -1, 1]]) / np.array(
            [[sqrt(2)], [sqrt(2)], [2.0]]
        )
        p = (
            np.array([[0.5, 0, c], [0, k, -(1 + d) * c], [0, -k, -(1 + d) * c], [-0.5, 0, c]])
            @ base
        )
        cases.append(
            (
                "split",
                np.vstack(
                    (np.c_[p, -h * np.ones(4)], np.r_[(g / mu - 1) * p[0], h * (1 / mu - 1)])
                ),
            )
        )
    for f in sorted((ROOT.parent / "open5b/certs").glob("al_*.json")):
        if "0.020" in f.name:
            continue
        data = json.loads(f.read_text())
        x = np.array([[float(Fraction(t)) for t in row] for row in data["contacts5"]])
        w = np.linalg.lstsq(
            np.vstack((x.T, np.ones(5))), [0.0, 0.0, 0.0, 0.0, 0.0, 1.0], rcond=None
        )[0]
        x = x[np.argsort(-w)]
        u, _, v = np.linalg.svd(B @ x[:4], full_matrices=False)
        b = x @ v[:3].T @ u[:, :3].T
        h = sqrt(x[0] @ x[0] - b[0] @ b[0])
        cases.append((f.stem, np.c_[b, [-h] * 4 + [h * (1 / w.min() - 1)]]))
    return cases


def sample(p: A, theta: A, n: int, sign: int) -> tuple[float, A, A]:
    """Ray lattice in the simplicial cones of the two closed labels."""
    y = np.array([np.diff([0, *q, n + 4]) - 1 for q in combinations(range(1, n + 4), 3)], float)
    z = np.c_[y[:, :3], np.zeros(len(y))]
    a = z[:, ::-1].cumsum(axis=1)[:, ::-1] @ B
    d = np.c_[a, y[:, :3] @ theta + sign * y[:, 3]]
    d /= np.linalg.norm(d, axis=1)[:, None]
    r = p[0] @ p[0]
    dx = d[:, :4][:, np.argsort(ORD, axis=1)].transpose(1, 0, 2)
    directions = np.concatenate((dx, np.broadcast_to(d[:, 4:], (*dx.shape[:2], 1))), axis=2)
    s = (directions @ p.T).min(axis=2)
    points = directions * np.minimum(s + np.sqrt(1 - r + s * s), sqrt(r))[:, :, None]
    best = -1.0
    size = 6 if sign < 0 else 24
    for start in range(0, 24, size):
        pts = points[start : start + size].reshape((-1, 5))
        norms = np.sum(pts**2, axis=1)
        for offset in range(0, len(pts), 96):
            m = norms[offset : offset + 96, None] + norms - 2 * pts[offset : offset + 96] @ pts.T
            i, j = np.unravel_index(m.argmax(), m.shape)
            if m[i, j] > best:
                best = m[i, j]
                pair = pts[[i + offset, j]]
                orders = ORD[start + np.array([i + offset, j]) // len(y)]
    return sqrt(best), pair, orders


def refine(p: A, theta: A, sign: int, pair: A, orders: A) -> tuple[float, A]:
    r = p[0] @ p[0]
    rows: list[A] = []
    for perm in orders:
        gaps = -np.diff(np.eye(5)[perm], axis=0)
        rows.append(np.vstack((gaps, sign * (np.eye(5)[4] - theta @ gaps))))

    def fun(t: A) -> float:
        return -float(np.sum((t[:5] - t[5:]) ** 2))

    def ineq(t: A) -> A:
        x = t.reshape((2, 5))
        return np.r_[
            rows[0] @ x[0],
            rows[1] @ x[1],
            r - (x * x).sum(axis=1),
            (1 - ((x[:, None] - p) ** 2).sum(axis=2)).ravel(),
        ]

    ans = minimize(
        fun,
        pair.ravel(),
        constraints=[
            dict(type="eq", fun=lambda t: t.reshape((2, 5))[:, :4].sum(axis=1)),
            dict(type="ineq", fun=ineq),
        ],
        method="SLSQP",
        options={"ftol": 1e-11, "maxiter": 80},
    )
    if not ans.success or ineq(ans.x).min() < -1e-8:
        return sqrt(-fun(pair.ravel())), pair
    return sqrt(-ans.fun), ans.x.reshape((2, 5))


def pilot(name: str, p: A) -> None:
    r = p[0] @ p[0]
    assert (
        np.max(abs((p * p).sum(1) - r)) < 1e-8
        and np.max(np.linalg.norm(p[None] - p[:, None], axis=2)) < 1 + 1e-8
    )
    best = 2.0
    for i, theta in enumerate(SCORES):
        vals = []
        for sign in [1, -1]:
            raw, x, o = sample(p, theta, 4, sign)
            val, pair = refine(p, theta, sign, x, o)
            vals.append((val, raw, pair, sign))
        v = max(vals, key=lambda t: t[0])
        if v[0] < best:
            best, raw0, sites, label = v
            opt = i
    fine = []
    for sign in [1, -1]:
        raw, x, o = sample(p, SCORES[opt], 7, sign)
        val, pair = refine(p, SCORES[opt], sign, x, o)
        fine.append((val, raw, pair, sign))
    v1, raw1, p1, s1 = max(fine, key=lambda t: t[0])
    if v1 > best:
        sites, label = p1, s1
    print(
        name,
        *(f"{x:.6f}" for x in [r, -p[0, 4]]),
        opt,
        *(f"{x:.6f}" for x in [raw0, best, raw1, v1]),
        label,
        " ".join(f"{x:.5f}" for x in sites.ravel()),
        flush=True,
    )


if __name__ == "__main__":
    for tag, pts in inputs():
        pilot(tag, pts)
