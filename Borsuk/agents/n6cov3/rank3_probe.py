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
from scipy.optimize import minimize  # type: ignore[import-untyped]

from pool import Point, dot, exact, make, orders, relation, require

type Vec = NDArray[np.float64]

H = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
SUPPORTS = (
    ((0, 1), (0, 1)),
    ((2, 3), (0, 1)),
    ((0, 1), (0, 2)),
    ((2, 3), (0, 3)),
    ((2, 1), (1, 2)),
    ((0, 3), (1, 3)),
)


class Result(Protocol):
    x: Vec


def lifts() -> tuple[Point, ...]:
    p, q, h = make()[0]
    zero = exact(0)
    return tuple(
        (tuple(p[a.index(i)] if i in a else zero for i in range(4)),
         tuple(q[b.index(i)] if i in b else zero for i in range(4)), h)
        for a, b in SUPPORTS
    )


def corners() -> None:
    u = (exact(F(3, 4)), exact(F(1, 4)), exact(0), exact(0))
    candidates = tuple((a, c, exact(0)) for a, c in product(orders(u), repeat=2))
    inside = [x for x in candidates if all(relation(x, y) >= 0 for y in lifts())]
    clear = [x for x in inside if all(relation(x, y) > 0 for y in lifts())]
    print("equal ownership corners, possible / strictly admissible:", len(inside), len(clear))
    for x in clear[:1]:
        print("corner", tuple(tuple(z[0] for z in v) for v in x[:2]))
    uniform = (exact(F(1, 4)),) * 4
    vertices = orders((exact(1), exact(0), exact(0), exact(0)))
    anchors = tuple((v, uniform, exact(0)) for v in vertices) + tuple((uniform, v, exact(0)) for v in vertices)
    n = 0
    for tet in combinations(anchors + tuple(clear), 4):
        if not all(dot(a, c, 0) + dot(b, d, 0) == F(1, 4) for (a, b, _), (c, d, _) in combinations(tet, 2)):
            continue
        n += 1
        if n > 2:
            print("nonanchor unit tetrahedron", [tuple(tuple(z[0] for z in v) for v in p[:2]) for p in tet])
            break
    else:
        print("only", n, "unit tetrahedra from these corners and anchors")


def propose(full: bool) -> None:
    h = np.array(H, dtype=np.float64)
    points = np.vstack((np.hstack((h, np.zeros_like(h))),
                        np.hstack((np.zeros_like(h), h)),
                        [np.r_[tuple(sum(float(sum(w) / 2) * h[i, j] for i, w in enumerate(a)) for j in range(3)),
                               tuple(sum(float(sum(w) / 2) * h[i, j] for i, w in enumerate(c)) for j in range(3))] * 1.1
                         for a, c, _ in lifts()]))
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
        d = np.zeros((6, 6))
        d[:3, 3:] = 2 * m[:3, 3:]
        return np.r_[d.ravel(), 0]

    def starts(i: int, alpha: float, rng: np.random.Generator) -> Vec:
        if i % 3 == 0:
            u = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            v = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            co = np.diag(np.cos(alpha * rng.uniform(0.55, 1.3, size=3)))
            si = np.diag(np.sqrt(1 - np.diag(co) ** 2))
            return np.block([[u @ co @ u.T, -u @ si @ v.T], [v @ si @ u.T, v @ co @ v.T]])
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
                lambda x: float(obj @ x), np.r_[data.ravel(), -1],
                jac=lambda _: obj, method="SLSQP",
                constraints=(
                    {"type": "eq", "fun": eq, "jac": deq},
                    {"type": "ineq", "fun": lambda x: np.r_[jac @ x - rhs, e(x) - lo, hi - e(x)],
                     "jac": lambda x: np.vstack((jac, de(x), -de(x)))},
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
        print(f"{lo}..{hi}: {len(good)}/8 converged; best (slack, energy) {max(good) if good else None}", flush=True)


def main() -> None:
    require(argv[1:] in ([], ["--full"], ["--corners"]), "usage: rank3_probe.py [--full|--corners]")
    if argv[1:] == ["--corners"]:
        corners()
    else:
        propose(argv[1:] == ["--full"])


if __name__ == "__main__":
    main()
