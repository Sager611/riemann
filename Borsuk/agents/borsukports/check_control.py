# ruff: noqa: INP001
"""Exact rational checks for the weighted-hexagon control."""

from fractions import Fraction as R

type Bounds = tuple[R, R]
type Matrix = tuple[tuple[R, ...], ...]


def _require(condition: bool, message: str) -> None:  # noqa: FBT001
    if not condition:
        raise ValueError(message)


def _mul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(
            sum((x * y for x, y in zip(row, col, strict=True)), R(0))
            for col in zip(*b, strict=True)
        )
        for row in a
    )


def _sq(a: Bounds) -> Bounds:
    lo, hi = a
    return (R(0) if lo <= 0 <= hi else min(lo * lo, hi * hi), max(lo * lo, hi * hi))


def _check() -> None:
    a, b = R(7, 10), R(1, 50)
    q = ((R(1), a, a), (a, R(1), b), (a, b, R(1)))
    inv = (
        ((1 + b) / (2 * b), -a / (2 * b), -a / (2 * b)),
        (
            -a / (2 * b),
            1 / (4 * b) + 1 / (2 * (1 - b)),
            1 / (4 * b) - 1 / (2 * (1 - b)),
        ),
        (
            -a / (2 * b),
            1 / (4 * b) - 1 / (2 * (1 - b)),
            1 / (4 * b) + 1 / (2 * (1 - b)),
        ),
    )
    _require(_mul(q, inv) == ((1, 0, 0), (0, 1, 0), (0, 0, 1)), "Q inverse")
    k = tuple(sum(row, R(0)) for row in inv)
    delta = 1 / (1 + 2 * sum(k, R(0)))
    _require(delta == R(1, 12), "radial shell")
    rx, ry = (1 + delta) / 2, (1 - delta) / 2
    z = (1, 0, 0)
    c = tuple(delta * (2 * x + y) for x, y in zip(k, z, strict=True))
    v = tuple(
        tuple((2 * inv[i][j] + z[i] * z[j] - c[i] * c[j] / delta) / 2 for j in range(3))
        for i in range(3)
    )
    _require(c == (R(-3, 2), R(5, 4), R(5, 4)), "affine constants")
    _require(v[0][1] == v[0][2] == -R(25, 4), "negative mixed dots")
    _require(v[1][1] + v[2][2] - 2 * v[1][2] == R(100, 49), "positive pair coefficient")

    g0, g1 = R(7337993, 10**7), R(7337994, 10**7)
    m0, m1 = R(5370861, 10**7), R(5370862, 10**7)
    _require(g0 * g0 < 1 - 1 / (4 * rx) < g1 * g1, "gamma interval")
    _require(m0 * m0 < 1 - 1 / (4 * rx) - R(1, 4) < m1 * m1, "m interval")
    d0, d1 = g0 - m1, g1 - m0
    _require(0 < d0 < d1 and d1 * d1 + R(1, 4) < 1, "short X edges")
    u0, u1 = m0 / d1, m1 / d0
    ls = ((-2 * rx * u1, -2 * rx * u0), (rx * (1 + u0), rx * (1 + u1)))
    aa = (
        (1 / (4 * d1 * d1) + rx * u0 * u0, 1 / (4 * d0 * d0) + rx * u1 * u1),
        (
            1 / (16 * d1 * d1) + R(1, 4) + rx * (1 + u0) ** 2 / 4,
            1 / (16 * d0 * d0) + R(1, 4) + rx * (1 + u1) ** 2 / 4,
        ),
    )
    roots = ((R(14, 100), R(15, 100)), (R(10, 100), R(11, 100)))
    for i, (lo, hi) in enumerate(roots):
        l0, l1 = ls[i]
        a0, a1 = aa[i]
        bcoef = v[i][i] / (c[i] * c[i])
        _require(
            a0 > 0 and bcoef > 0 and bcoef * delta * delta < ry,
            "unique positive root",
        )
        _require(
            a1 * lo * lo
            + bcoef * _sq((delta + l0 * lo, delta + l1 * lo))[1]
            + l1 * lo
            - ry
            < 0,
            "lower root bound",
        )
        _require(
            a0 * hi * hi
            + bcoef * _sq((delta + l0 * hi, delta + l1 * hi))[0]
            + l0 * hi
            - ry
            > 0,
            "upper root bound",
        )
    _require(
        delta + ls[0][1] * roots[0][0] < 0 and delta + ls[1][0] * roots[1][0] > 0,
        "positive exterior scales",
    )
    _require(
        2 * ry - ls[0][1] * roots[0][0] - ls[1][1] * roots[1][1] > 1,
        "negative-dot exterior pairs exceed diameter",
    )
    u = roots[1][1]
    _require(
        u * u + R(100, 49) * ((delta + ls[1][1] * u) / c[1]) ** 2 < 1,
        "third pair is short",
    )
    print("weighted hexagon: root signs, all three radial lifts, long 01/02, short 12")  # noqa: T201


if __name__ == "__main__":
    _check()
