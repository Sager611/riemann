"""Exact 72-point obstruction to the actual frozen-list patch."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, isqrt
from sys import argv

import prism_block as core

Interval = tuple[Q, Q]
Box = tuple[Interval, ...]
INDEX = range(8)
TURN = (2, 3, 6, 7, 0, 1, 4, 5)  # new index -> old
LABELS = (0, 4, 6, 2)
FIRST_LAYER, FIRST_GATE, FIRST_BLOCKER = 8, 12, 16
CAP = Q(47, 50)
DEN = 10**7
# Target, label, eight barycentrics and height (last nine entries divided by DEN).
ROWS = """\
8 3 -1651919 -1651919 -1651919 2991231 2991131 2991131 2991131 2991133 -2649358
8 2 -1341792 -1341792 2805155 -1341792 2805055 2805055 2805055 2805056 -3769529
8 1 -1532938 2919843 -1532938 -1532938 2919743 2919743 2919743 2919742 -3135640
8 4 -1030961 -1030961 -1030961 -1030961 3976662 3976562 3429742 2740878 -3480288
8 5 -1030961 -1030961 -1030961 -1030961 3976562 3976662 3429742 2740878 -3480288
8 6 -1053271 -1053271 -1053271 -1053271 3855736 3855736 3855836 2645776 -3383345
8 7 -1101125 -1101125 -1101125 -1101125 3693920 3693920 3322640 3694020 -3251906
12 3 -975042 3566059 4309277 4309377 -642682 -210207 -197294 -159488 3818866
12 2 -922156 3587669 5550908 3415455 -640742 -640742 413034 -763426 3448239
12 1 -951293 4809012 4265709 2995517 -709386 207536 -186615 -430480 3808199
12 4 -1257529 3034341 3034341 3034341 3034441 -1257529 1635121 -1257527 3911532
12 5 724643 2503347 2503347 2503347 -1262527 2503447 -902691 1427087 4728080
12 6 -1094429 3525833 1601497 3525833 -1094429 -510245 3525933 520007 4202566
12 7 -977472 3226883 3226883 3226883 -977472 -9242 -943447 3226984 4242389
"""


def _require(test: bool, msg: str) -> None:
    if not test:
        raise ValueError(msg)


def _point_box(coords: tuple[Q, ...]) -> Box:
    return tuple((a, a) for a in coords)


def _d2(x: Box, y: Box) -> Interval:
    lo, hi = Q(0), Q(0)
    for (a, b), (c, d), weight in zip(x, y, (Q(1, 2),) * 8 + (Q(1),), strict=True):
        u, v = a - d, b - c
        lo += weight * (min(u * u, v * v) if u * v > 0 else 0)
        hi += weight * max(u * u, v * v)
    return lo, hi


def _turn(x: Box) -> Box:
    a, b = x[-1]
    return (*(x[i] for i in TURN), (-b, -a))


def _surds() -> tuple[core.Point, ...]:
    vertices = tuple((tuple(Q(i == j) for i in INDEX), (Q(0), Q(0))) for j in INDEX)
    p = core._layer(core.S, 0, 6, 1)  # noqa: SLF001
    r = core._layer(core.A, 4, 2, -1)  # noqa: SLF001
    layers = (p, r, core._complement(p), core._complement(r))  # noqa: SLF001
    supports = (core.S, core.A, core.INDEX - core.S, core.INDEX - core.A)
    gates = tuple(
        core._gate(s, j, sign)  # noqa: SLF001
        for s, j, sign in zip(supports, LABELS, (-1, 1, -1, 1), strict=True)
    )
    return vertices + layers + gates


def _core_boxes(surds: tuple[core.Point, ...]) -> list[Box]:
    scale = 10**30
    rad = core.RAD * scale**2
    a = isqrt(rad.numerator // rad.denominator)
    lo, hi = Q(a, scale), Q(a + 1, scale)
    _require(lo**2 <= core.RAD <= hi**2, "bad square-root enclosure")
    result = []
    for mu, (u, v) in surds:
        s, t = u + v * lo, u + v * hi
        result.append((*_point_box(mu), (min(s, t), max(s, t))))
    return result


def _line_contact(x: Box, j: int, endpoint: tuple[int, ...]) -> Box:
    z = tuple(Q(n, DEN) for n in endpoint)
    _require(sum(z[:8]) == 1 and abs(z[-1]) < Q(1, 2), "bad endpoint coordinates")
    start = tuple(Q(i == j) for i in range(9))
    step = tuple(u - v for u, v in zip(z, start, strict=True))

    def on_line(t: Q) -> Box:
        return _point_box(tuple(u + t * v for u, v in zip(start, step, strict=True)))

    lo, hi = Q(0), Q(1)
    _require(_d2(x, on_line(lo))[1] < 1 < _d2(x, on_line(hi))[0], "bad root bracket")
    for _ in range(44):
        mid = (lo + hi) / 2
        a, b = _d2(x, on_line(mid))
        if b < 1:
            lo = mid
        else:
            _require(a > 1, "unseparated root midpoint")
            hi = mid
    return tuple(
        (min(a, b), max(a, b))
        for (a, _), (b, _) in zip(on_line(lo), on_line(hi), strict=True)
    )


def _height_bound(points: list[Box]) -> None:
    _require(
        all(-Q(1, 2) < x[-1][0] <= x[-1][1] < Q(1, 2) for x in points),
        "outside pole-free height range",
    )


def _lower_bound_for_prism() -> None:
    p = core._projected_test(core.S, Q(27, 50))  # noqa: SLF001
    q = core._projected_test((core.INDEX - core.S) | {0}, Q(509, 1000))  # noqa: SLF001
    _require(p[0][0] == max(p[0]) and q[0][0] == max(q[0]), "different prisms")
    for x in (p, q):
        _require(
            sum(x[0]) == 1 and sum(v * v for v in x[0]) <= 1 + 2 * min(x[0]),
            "planar prism point outside W",
        )
    a, b = core._d2(p, q)  # noqa: SLF001
    _require(a > CAP and b == 0, "prism bound not large enough")


def _check_pairs(
    surds: tuple[core.Point, ...],
    points: list[Box],
    labels: list[int],
    targets: list[int | None],
) -> tuple[set[tuple[int, int]], Q]:
    expected = set(combinations(INDEX, 2)) | {(8, 10), (9, 11)}
    expected |= {(8 + k, 12 + k) for k in range(len(LABELS))}
    expected |= {(12, 13), (12, 15), (13, 14), (14, 15)}
    gates = set()
    worst_frozen = Q(0)
    for i, j in combinations(range(len(points)), 2):
        if j < FIRST_BLOCKER:
            a, b = core._d2(surds[i], surds[j])  # noqa: SLF001
            cmp = core._sgn((a - 1, b))  # noqa: SLF001
            _require(
                cmp == 0 if (i, j) in expected else cmp < 0,
                f"bad core edge {(i, j)}",
            )
            _require(core._sgn((a, b)) > 0, "coincident core points")  # noqa: SLF001
            if labels[i] == labels[j] and i < FIRST_LAYER:
                _require(core._sgn((a - CAP, b)) < 0, "anchor would be active")  # noqa: SLF001
        elif targets[j] == i:
            _require(labels[i] != labels[j], "same-label forced unit edge")
            gates.add((i, j))  # equality proved by the unique root and isometry
        else:
            a, b = _d2(points[i], points[j])
            _require(0 < a <= b < 1, f"bad noncontact pair {(i, j)}")
            if labels[i] == labels[j]:
                _require(b < CAP, f"blocker not frozen {(i, j)}")
                worst_frozen = max(worst_frozen, b)
    return expected | gates, worst_frozen


def _check_graph(
    edges: set[tuple[int, int]],
    labels: list[int],
    targets: list[int | None],
) -> None:
    active = [
        (i - FIRST_LAYER, j - FIRST_LAYER)
        for i, j in edges
        if FIRST_LAYER <= i < j < FIRST_BLOCKER
    ]
    choices = ((j, len(INDEX)) for j in labels[FIRST_LAYER:FIRST_BLOCKER])
    _require(
        all(any(c[i] == c[j] for i, j in active) for c in product(*choices)),
        "patch lists are colourable",
    )
    base = (*INDEX, *LABELS, 3, 5, 3, 5)
    repair = (*base, *(int(base[x] == 0) for x in targets if x is not None))
    _require(
        len(repair) == len(labels) and all(repair[i] != repair[j] for i, j in edges),
        "invalid unrestricted eight-colouring",
    )


def _main() -> None:
    surds = _surds()
    _require(all(sum(mu) == 1 for mu, _ in surds), "bad core barycentrics")
    for start in (FIRST_LAYER, FIRST_GATE):
        for k in range(len(LABELS)):
            mu, (a, b) = surds[start + k]
            rotated = tuple(mu[i] for i in TURN), (-a, -b)
            _require(rotated == surds[start + (k + 1) % len(LABELS)], "bad core orbit")
    points = _core_boxes(surds)
    labels = [*INDEX, *LABELS, *LABELS]
    targets: list[int | None] = [None] * len(points)
    rows = ROWS.splitlines()
    if argv[1:] == ["--mutate"]:
        rows.pop()
    for row in rows:
        target, label, *endpoint = map(int, row.split())
        _require(target in (FIRST_LAYER, FIRST_GATE) and label in INDEX, "bad row")
        y = _line_contact(points[target], label, tuple(endpoint))
        for k in range(len(LABELS)):
            points.append(y)
            labels.append(label)
            targets.append(target + k)
            y, label = _turn(y), TURN.index(label)
    desired = {
        (x, j)
        for x in range(FIRST_LAYER, FIRST_BLOCKER)
        for j in INDEX
        if labels[x] != j
    }
    observed = set(zip(targets[FIRST_BLOCKER:], labels[FIRST_BLOCKER:], strict=True))
    _require(
        observed == desired and len(points) == FIRST_BLOCKER + len(desired),
        "incomplete frozen list deletions",
    )
    _height_bound(points)
    for x, j in zip(points, labels, strict=True):
        _require(x[j][0] > max(x[k][1] for k in INDEX if k != j), "wrong nearest label")
    edges, worst_frozen = _check_pairs(surds, points, labels, targets)
    _lower_bound_for_prism()
    _check_graph(edges, labels, targets)
    micro = ceil(worst_frozen * 10**6)
    print(f"{len(points)} points; {len(edges)} unit pairs")
    print(f"All {len(desired)} frozen list deletions; same-label bound {micro}/1000000")


if __name__ == "__main__":
    _main()
