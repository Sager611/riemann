"""Exact replay of the 16-point frozen-prism blocker over Q(sqrt(RAD))."""

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv

Surd = tuple[Q, Q]  # a + b sqrt(RAD)
Point = tuple[tuple[Q, ...], Surd]
INDEX = frozenset(range(8))
S, A = frozenset((0, 1, 2, 3)), frozenset((0, 1, 4, 5))
ALPHA, D = Q(1408, 8313), Q(264, 8313)
B = Q(7175, 16626)
ELL = (1 - 10 * ALPHA - 2 * D) / 8
RHO, BETA = Q(937, 938), Q(75, 3752)
DOT = RHO * (D - 3 * ALPHA) / 2 + 2 * BETA * (D + ALPHA)
GATE_RADIUS_SQ = Q(3, 4) * (ALPHA + D) ** 2 + 3 * ALPHA**2 + D**2
RAD = Q(3, 4) - GATE_RADIUS_SQ + DOT
DELTA = 4 * BETA / 3
DIMENSION = 8
RESERVE = DIMENSION


def _layer(support: frozenset[int], j: int, k: int, sign: int) -> Point:
    r = tuple(1 if i in support else -1 for i in range(DIMENSION))
    w = tuple((4 * (int(i == j) - int(i == k)) - r[i]) / Q(3) for i in range(DIMENSION))
    mu = tuple(Q(1, 8) + RHO * s / 4 + BETA * t for s, t in zip(r, w, strict=True))
    return mu, (-B * sign, Q(sign))


def _complement(p: Point) -> Point:
    return tuple(Q(1, 4) - m for m in p[0]), p[1]


def _gate(support: frozenset[int], j: int, side: int) -> Point:
    mu = tuple(
        ELL + (2 * (ALPHA + D) if i == j else Q(0) if i in support else 2 * ALPHA)
        for i in range(DIMENSION)
    )
    return mu, (B * side, Q(0))


def _projected_test(support: frozenset[int], contrast: Q) -> Point:
    mu = tuple(
        Q(1, 8) + contrast * (int(i in support) - Q(len(support), 8))
        for i in range(DIMENSION)
    )
    return mu, (Q(0), Q(0))


def _d2(x: Point, y: Point) -> Surd:
    a, b = (u - v for u, v in zip(x[1], y[1], strict=True))
    d = sum(((u - v) ** 2 for u, v in zip(x[0], y[0], strict=True)), Q(0)) / 2
    return d + a * a + RAD * b * b, 2 * a * b


def _sign(q: Q) -> int:
    return (q > 0) - (q < 0)


def _sgn(x: Surd) -> int:
    a, b = x
    if a * b >= 0:
        return _sign(a or b)
    return _sign(a) * _sign(a * a - RAD * b * b)


def _require(test: bool, message: str) -> None:
    if not test:
        raise ValueError(message)


def _check_swap_budget(x: Point, j: int, s: frozenset[int], gap: Q, y: Point) -> None:
    mu, _ = x
    _require(
        j in s and mu[j] - max(mu[k] for k in INDEX - {j}) == gap,
        "wrong nearest-label gap",
    )
    a, b = _d2(x, y)
    _require(
        0 < 2 * gap < 1 and _sgn((a - (1 - 2 * gap) ** 2, b)) > 0,
        "safe-swap budget not blocked",
    )


def _main() -> None:
    h_lower = _sgn((-B - Q(1, 5), Q(1)))
    h_upper = _sgn((-B - Q(41, 200), Q(1)))
    _require(RAD > 0 and h_lower > 0 > h_upper, "invalid layer height")
    gate_cross_sq = 4 * B**2 + 8 * ALPHA**2 + 4 * ALPHA * D + 4 * D**2
    _require(gate_cross_sq == 1, "bad gate heights")
    vertices = tuple(
        (tuple(Q(i == j) for i in range(DIMENSION)), (Q(0), Q(0)))
        for j in range(DIMENSION)
    )
    p, r = _layer(S, 0, 6, 1), _layer(A, 4, 2, -1)
    layers = (p, _complement(p), r, _complement(r))
    supports = (S, INDEX - S, A, INDEX - A)
    base = (0, 6, 4, 2)
    specs = tuple(zip(supports, base, (-1, -1, 1, 1), strict=True))
    gates = tuple(_gate(s, j, sign) for s, j, sign in specs)
    off = layers + gates
    if argv[1:] == ["--mutate"]:
        off = (*off[:-1], (off[-1][0], (B - Q(1, 1000000), Q(0))))
    points = vertices + off
    _require(all(sum(mu) == 1 for mu, _ in points), "invalid barycentrics")
    for x, g, (support, j, _) in zip(layers, gates, specs, strict=True):
        tests = (
            _projected_test((INDEX - support) | {j}, Q(509, 1000)),
            _projected_test(support, Q(1, 2)),
        )
        for y in tests:
            _require(
                y[0][j] == max(y[0])
                and all(
                    _sgn((a - 1, b)) <= 0 for a, b in (_d2(y, v) for v in vertices)
                ),
                "bad prism test",
            )
        _check_swap_budget(x, j, support, DELTA, tests[0])
        _check_swap_budget(g, j, support, 2 * D, tests[1])
    edges: set[tuple[int, int]] = set()
    distance: dict[tuple[int, int], Surd] = {}
    for i, j in combinations(range(len(points)), 2):
        a, b = _d2(points[i], points[j])
        distance[i, j] = (a, b)
        cmp = _sgn((a - 1, b))
        _require(cmp <= 0, f"incompatible pair {(i, j)}")
        if cmp == 0:
            edges.add((i, j))
    marked = {(8, 12), (9, 13), (10, 14), (11, 15)}
    expected = {(8, 9), (10, 11)} | marked | set(product((12, 13), (14, 15)))
    _require(
        edges == set(combinations(range(DIMENSION), 2)) | expected,
        "incorrect diameter graph",
    )
    parents = base * 2
    for x in product(*((i, RESERVE) for i in parents)):
        monochromatic = any(x[i - DIMENSION] == x[j - DIMENSION] for i, j in expected)
        _require(monochromatic, "frozen-label colouring exists")
    palette = (1, 7, 4, 2, 0, 6, RESERVE, RESERVE)
    _require(
        all(
            j == RESERVE or max(mu) - mu[j] <= DELTA
            for (mu, _), j in zip(off, palette, strict=True)
        ),
        "bad repair lists",
    )
    for colors in (palette, (*base, 3, 3, 5, 5)):
        labels = (*range(DIMENSION), *colors)
        _require(
            all(
                _sgn((a - 1, b)) < 0
                for (i, j), (a, b) in distance.items()
                if labels[i] == labels[j]
            ),
            "bad repair",
        )
    print(f"16 points, {len(edges)} unit pairs; frozen prisms + arbitrary reserve fail")
    print(f"Sharp deficit {DELTA}; half-gap outer-prism swaps give only nearest labels")
    print("Exact 9-colour repair at sharp deficit; unrestricted 8-colour repair")


if __name__ == "__main__":
    _main()
