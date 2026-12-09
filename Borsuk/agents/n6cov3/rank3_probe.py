#!/usr/bin/env python3
"""Bounded proposal for the rank-three ambient gate, not a certificate."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from fractions import Fraction as F
from itertools import combinations, product
from sys import argv
from typing import Protocol

import numpy as np
from numpy.typing import NDArray
from pool import Point, dot, exact, make, orders, relation, require
from rank2 import LIFTS

type Vec = NDArray[np.float64]

H = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


class Result(Protocol):
    x: Vec


def lifts() -> tuple[Point, ...]:
    p, q, h = make()[0]
    zero = exact(0)
    return tuple(
        (
            tuple(p[a.index(i)] if i in a else zero for i in range(4)),
            tuple(q[b.index(i)] if i in b else zero for i in range(4)),
            h,
        )
        for a, b in LIFTS
    )


def corners(mutate: bool) -> None:
    u = (exact(F(3, 4)), exact(F(1, 4)), exact(0), exact(0))
    candidates = tuple((a, c, exact(0)) for a, c in product(orders(u), repeat=2))
    base = lifts()
    inside = [x for x in candidates if all(relation(x, y) >= 0 for y in base)]
    clear = [x for x in inside if all(relation(x, y) > 0 for y in base)]
    require(len(inside) == len(clear) == 18, "outward corner count")
    ps = ((1, 1, 1, 1), (1, 0, 0, 3), (1, 0, 3, 0), (1, 3, 0, 0))
    qs = (
        (0, 0, 0, 4),
        (1, 0, 3, 0),
        (0, 3, 1, 0),
        (3, 0, 1, 0) if mutate else (3, 1, 0, 0),
    )
    tet: tuple[Point, ...] = tuple(
        (tuple(exact(F(t, 4)) for t in p), tuple(exact(F(t, 4)) for t in q), exact(0))
        for p, q in zip(ps, qs, strict=True)
    )
    require(
        all(
            sum(p) == sum(q) == 4 and sum(t * t for t in p + q) == 20
            for p, q in zip(ps, qs, strict=True)
        ),
        "saturated profile",
    )
    require(
        all(
            dot(a, c, 0) + dot(b, d, 0) == F(1, 4)
            for (a, b, _), (c, d, _) in combinations(tet, 2)
        ),
        "lost unit tetrahedron",
    )
    require(all(x in clear for x in tet[1:]), "corner compatibility")
    print("exact: 18 admissible double-owner corners; exhibited mixed unit tetrahedron")


def propose(full: bool) -> None:
    from scipy.optimize import minimize  # type: ignore[import-untyped]

    h = np.array(H, dtype=np.float64)
    points = np.vstack(
        (
            np.hstack((h, np.zeros_like(h))),
            np.hstack((np.zeros_like(h), h)),
            [
                np.r_[
                    tuple(
                        sum(float(sum(w) / 2) * h[i, j] for i, w in enumerate(a))
                        for j in range(3)
                    ),
                    tuple(
                        sum(float(sum(w) / 2) * h[i, j] for i, w in enumerate(c))
                        for j in range(3)
                    ),
                ]
                * 1.1
                for a, c, _ in lifts()
            ],
        )
    )
    target = points if full else points[:8]
    norm = np.sum(points * points, axis=1)
    norm2 = np.sum(target * target, axis=1)
    lhs = np.einsum("ia,jb->ijab", points, target).reshape(-1, 36)
    rhs = ((norm[:, None] + norm2[None, :] - 8) / 2).ravel()
    ii, jj = np.triu_indices(6)
    jac = np.column_stack((lhs, -np.ones(len(rhs))))
    obj = np.zeros(37)
    obj[-1] = -1

    def eq(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        return (m.T @ m - np.eye(6))[ii, jj]

    def deq(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        d = np.zeros((len(ii), 6, 6))
        for k, (i, j) in enumerate(zip(ii, jj, strict=True)):
            d[k, :, i] += m[:, j]
            d[k, :, j] += m[:, i]
        return np.column_stack((d.reshape(len(ii), 36), np.zeros(len(ii))))

    def e(x: Vec) -> float:
        return float(np.sum(x[:-1].reshape(6, 6)[:3, 3:] ** 2))

    def de(x: Vec) -> Vec:
        m = x[:-1].reshape(6, 6)
        d = np.zeros(37, dtype=np.float64)
        d[:36].reshape(6, 6)[:3, 3:] = 2 * m[:3, 3:]
        return d

    def starts(i: int, alpha: float, rng: np.random.Generator) -> Vec:
        if i % 3 == 0:
            u = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            v = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            co = np.diag(np.cos(alpha * rng.uniform(0.55, 1.3, size=3)))
            si = np.diag(np.sqrt(1 - np.diag(co) ** 2))
            mat: Vec = np.empty((6, 6), dtype=np.float64)
            mat[:3, :3], mat[:3, 3:] = u @ co @ u.T, -u @ si @ v.T
            mat[3:, :3], mat[3:, 3:] = v @ si @ u.T, v @ co @ v.T
            return mat
        m = np.linalg.qr(rng.normal(size=(6, 6)))[0]
        if i % 3 == 2:
            m[:, 0] *= -1
        return m

    rng = np.random.default_rng(62603)
    for lo, hi in ((0.01, 0.25), (0.25, 0.9), (0.9, 1.5)):
        good: list[tuple[float, float]] = []
        for i in range(8):
            data = starts(i, float(np.arcsin(np.sqrt((lo + hi) / 6))), rng)
            out: Result = minimize(
                lambda x: float(obj @ x),
                np.r_[data.ravel(), -1],
                jac=lambda _: obj,
                method="SLSQP",
                constraints=(
                    {"type": "eq", "fun": eq, "jac": deq},
                    {
                        "type": "ineq",
                        "fun": lambda x: np.r_[jac @ x - rhs, e(x) - lo, hi - e(x)],
                        "jac": lambda x: np.vstack((jac, de(x), -de(x))),
                    },
                ),
                options={"maxiter": 160, "ftol": 1e-10},
            )
            x = out.x
            en = e(x)
            if float(np.max(np.abs(eq(x)))) < 1e-7 and lo - 1e-7 <= en <= hi + 1e-7:
                slack = float(np.min(lhs @ x[:-1] - rhs))
                good.append((slack, en))
                if slack > 1e-7:
                    print("strict proposal", slack, en, x[:-1].reshape(6, 6).tolist())
                    return
        print(
            f"{lo}..{hi}: {len(good)}/8 converged; "
            f"best (slack, energy) {max(good) if good else None}",
            flush=True,
        )


def main() -> None:
    require(
        argv[1:] in ([], ["--full"], ["--corners"], ["--mutate"]),
        "usage: rank3_probe.py [--full|--corners|--mutate]",
    )
    if argv[1:] in (["--corners"], ["--mutate"]):
        corners(argv[1:] == ["--mutate"])
    else:
        propose(argv[1:] == ["--full"])


if __name__ == "__main__":
    main()
