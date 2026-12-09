"""Exact replays of triangle transport, the deep-cell bound, and freeze barrier."""

# ruff: noqa: INP001
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import floor, isqrt
from sys import stdout

T2 = Fraction(998001, 10**6)
R0 = Fraction(1521, 5000)
R1 = Fraction(1, 3)
LAMBDA = Fraction(7, 40)
SPAN = 24
EDGE_STEP = 7
STEPS = ((0, 3, 10, 17), (3, 6, 13, 20), (6, 7, 14, 22))


def _need(ok: bool, message: str) -> None:  # noqa: FBT001
    if not ok:
        raise ArithmeticError(message)


def _edge(i: int, j: int) -> bool:
    s = abs(i - j)
    return min(s, SPAN - s) >= EDGE_STEP


def _abstract(steps: tuple[tuple[int, int, int, int], ...] = STEPS) -> None:
    for i, j in combinations(range(SPAN), 2):
        angle = Fraction(360, SPAN) * min(j - i, SPAN - (j - i))
        _need(_edge(i, j) == (angle > (120 if i % 3 == j % 3 else 100)), "edge formula")

    @cache
    def alpha(vertices: tuple[int, ...]) -> int:
        if not vertices:
            return 0
        i, *rest = vertices
        neighbours_removed = tuple(j for j in rest if not _edge(i, j))
        return max(alpha(tuple(rest)), 1 + alpha(neighbours_removed))

    vertices = tuple(range(SPAN))
    owned = sum(alpha(vertices[k::3]) for k in range(3))
    shared = alpha(vertices)
    _need(2 * shared + owned < SPAN, "V2 obstruction count")
    _need(
        all(any(_edge(i, j) for j in vertices[i % 3 :: 3]) for i in vertices),
        "conflicted",
    )

    end = steps[0][0]
    for step in steps:
        i, j, k, m = step
        _need(i == end and len(set(step)) == len(step), "transport path")
        _need(all(0 <= v < SPAN for v in step), "vertex range")
        _need(
            all(_edge(u, v) for u, v in ((i, k), (i, m), (j, k), (j, m), (k, m))),
            "twin triangles",
        )
        end = j
    _need(_edge(steps[0][0], end), "transport closing edge")
    delta = 9 * R1 - 3 * T2
    _need(4 * len(steps) ** 2 * delta < T2, "transport margin")
    # Literal b-angle of vertices 0 and 3 is 45 degrees. sqrt(2)/2 < 3/4.
    _need(Fraction(1, 32) > 4 * delta, "depth margin")
    _need(Fraction(3, 4) ** 2 > Fraction(1, 2), "depth angle bound")
    stdout.write(f"24-point obstruction: shared {shared}, own {owned}; transport OK\n")


def _d2(r: Fraction) -> Fraction:
    return Fraction(179, 300) - Fraction(7, 5) * r


def _downsqrt(q: Fraction) -> Fraction:
    scale = 10**6
    return Fraction(isqrt(q.numerator * scale**2 // q.denominator), scale)


def _ell(r: Fraction) -> Fraction:
    return 1 - 2 * (1 - 1 / (2 * r)) ** 2


def _deep(bins: int = 6) -> None:
    slack: list[Fraction] = []
    for i in range(bins):
        a = R0 + (R1 - R0) * Fraction(i, bins)
        b = a + (R1 - R0) / bins
        d2 = _d2(b)
        aa = _ell(a)
        bb = _downsqrt(1 - _ell(b) ** 2)
        rho = _downsqrt(a)
        h0 = _downsqrt(d2 * (1 - 1 / (4 * a)))
        s0 = (h0 + Fraction(187, 500)) / 2
        _need(0 < aa <= _ell(b) <= Fraction(1, 2) and bb > 0, "contact angular bounds")
        _need(rho > 0 and 0 < s0 < a < b, "slice endpoints")
        for s in (s0, a, b):
            bound = (1 - max(a, s) - s) / (2 * rho)
            for h in (h0, 2 * s - Fraction(187, 500)):
                _need(h >= 0 and h * h < d2, "tangent domain")
                rem = bound - aa * h
                margin = bb**2 * (d2 - h**2) - max(Fraction(0), rem) ** 2
                _need(margin > 0, f"contact slack in slice {i}, s={s}, h={h}")
                slack.append(margin)
    _need(Fraction(187, 500) < T2 / 2 - Fraction(1, 8), "ball test slack")
    for r in (R0, R1):
        _need(r + LAMBDA * r + (1 - LAMBDA) * _d2(r) < T2 / 2, "short edge cap")
    lower = floor(min(slack) * 10**6)
    stdout.write(f"Deep cutoff: {len(slack)} tests; squared slack > {lower}/10^6\n")


def _freeze() -> None:
    # P_i=(R q_i,0), Z_j=(0,R f_j), D_ij=(q_i/2,-R f_j/2), R^2=1/3.
    r = R1
    quarter = Fraction(1, 4)
    _need(quarter + r / 4 == r and quarter > _d2(r), "deep norm and cutoff")
    _need(r / 4 > Fraction(1, 16), "deep patch depth")
    _need(2 * r + Fraction(1, 3) == 1 and r / 4 < Fraction(1, 9), "contact-deep cap")
    _need(3 * r == 1 and 2 * r < T2, "triangles and contact-pole pairs")
    _need(quarter + 9 * r / 4 == 1 and quarter + 3 * r / 4 < T2, "pole-deep pairs")
    _need(3 * quarter + 3 * r / 4 == 1 and 3 * quarter < T2, "deep-deep pairs")
    stdout.write("Freeze-all-deep fails PLE: unit triangle loses all contact colours\n")


def _rigid() -> None:
    _need(Fraction(4, 9) * (1 - T2) < Fraction(1, 24) ** 2, "weight deviation")
    _need(3 * (R1 - Fraction(3, 4096)) < T2, "rigid cell triangle bound")
    stdout.write("Same-owner rigid-list triangle exclusion: exact slack OK\n")


if __name__ == "__main__":
    _abstract()
    _deep()
    _freeze()
    _rigid()
