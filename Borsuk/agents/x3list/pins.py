"""Exact 17-point witness and constants for the angular loan bound."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import product
from sys import stdout

from fans import Point, geometry, graph, require

PATCH = (
    (4403102, 0, 99903016, 0),
    (-24700, 15139633, 98845419, 0),
    (-15164333, -15139633, 98845419, 0),
    (4403102, 0, 2307, 99904170),
    (-24700, 15139633, 2283, 98846561),
    (-15164333, -15139633, 2283, 98846561),
)
EXTRA = (
    (88809709, -2601811, -44722451, -2998200),
    (-89260915, -90991721, -44922812, -3449419),
    (91411521, 2601811, -44722451, -2998200),
    (1730807, 90991721, -44922812, -3449419),
    (88809709, -2601811, -2999199, -44722898),
    (-89260915, -90991721, -3450416, -44923252),
    (91411521, 2601811, -2999199, -44722898),
    (1730807, 90991721, -3450416, -44923252),
)


def _shrink(p: Point) -> Point:
    a, b, c, d = (v * 999999 // 1000000 for v in p)
    return a, b, c, d


def _constants() -> None:
    t2 = Q(998001, 1000000)
    eps, r0 = 1 - t2, Q(1521, 5000)
    low, loan = Q(73, 1000), Q(1, 20)
    gamma, s = Q(3, 10000), Q(107, 125)
    require((1 / (2 * r0) - 1) ** 2 + Q(3, 4) ** 2 < 1, "row sine")
    rho = Q(11, 20)
    require(
        rho**2 < r0 and 4 * rho + Q(1, 2) > low * (3 / r0 + 8), "small-W monotonicity",
    )
    require(
        t2 > Q(2, 3) and (t2 - Q(2, 3)) ** 2 > (Q(1, 2) + low) ** 2 / 3,
        "small-W upper distance",
    )
    require((Q(1, 2) + gamma + 8 * eps) ** 2 + s**2 < 1, "near-edge sine")
    k = s * loan
    require(k * low - k * k / 2 > eps + 2 * gamma / 3, "rigid angular margin")
    a, chord, gap = Q(3, 25), Q(49, 50), Q(1, 50)
    require(4 * s**2 / (3 + 16 * eps) > chord**2, "near-edge chord")
    require(a * s * gap > eps and gap / (2 * a * chord) < s, "narrow outward loan")
    f = gap / (2 * chord)
    m = 2 * f
    require(
        k > m and (k - m) * a - k * f * f / a - m * m / 2 > eps,
        "rigid-safe large loan",
    )


def _check(extra: tuple[Point, ...], *, blocked: bool) -> None:
    patch = tuple(map(_shrink, PATCH))
    owners, lists = geometry(patch, extra)
    require(owners == (0, 1, 2, 0, 1, 2), "strict patch owners")
    require(all(c > 0 and d >= 0 for _, _, c, d in patch), "one half-open 120° sector")
    edges = graph(patch)
    require({(0, 3), (0, 4), (0, 5), (1, 3), (2, 3)} <= edges, "pin edges")
    contacts_only = tuple(allowed & {0, 1, 2} for allowed in lists)
    if blocked:
        full = frozenset(range(5))
        expected = (full, {1, 3, 4}, {2, 3, 4}, full, {1, 3, 4}, {2, 3, 4})
        require(lists == expected, "actual lists force the four pins")
    has_colouring = any(
        all(c[i] != c[j] for i, j in edges) for c in product(*contacts_only)
    )
    require(has_colouring != blocked, "contact-only solvability")
    c = (3, 3, 3, 4, 4, 4)
    require(all(c[i] != c[j] for i, j in edges), "reserves rescue the set")


def _main() -> None:
    _constants()
    extra = tuple(map(_shrink, EXTRA))
    _check(extra, blocked=True)
    # Removing just the first exterior witness restores contact-only colourability.
    _check(extra[1:], blocked=False)
    _check((), blocked=False)
    stdout.write("Exact loan constants and 17-point sector obstruction OK\n")


if __name__ == "__main__":
    _main()
