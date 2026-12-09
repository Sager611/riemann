"""Wave 2: adversarial tests of adaptive near-max labels."""

from dataclasses import replace
from fractions import Fraction
from itertools import combinations, product

from check import (
    ONE,
    Q5,
    ZERO,
    Case,
    Point,
    V,
    check_rejection,
    d2,
    graph,
    q,
    require,
    rigid,
    verify_colouring,
)

DELTA = q(1, 16)
EXTRA = 8
INDEX = frozenset(range(8))
TOP = frozenset((0, 1, 2, 3))
BOTTOM = frozenset((0, 1, 4, 5))


def layer(support: frozenset[int], sign: int) -> Point:
    return Point(tuple(q(3 if j in support else -1, 8) for j in range(8)), q(sign, 4))


def robust() -> Case:
    f = Fraction
    a, b, gap = f(12, 25), f(29, 64), f(1, 14)
    scale = 1 / (f(1, 4) + a * a + f(3, 2) * a * b + f(15, 16) * b * b)
    h = f(1, 2) - scale / 4

    def point(support: frozenset[int], contrast: Fraction, height: Fraction) -> Point:
        mu = tuple(Q5(f(1, 8) + contrast * (int(i in support) - f(len(support), 8))
                      + gap * (int(i == 0) - f(1, 8))) for i in range(8))
        return Point(mu, Q5(height))

    x = point(frozenset((0, 1, 2, 3)), scale * a, h)
    y = point(frozenset((0, 4, 5, 6, 7)), scale * b, -h)
    base = rigid()
    return replace(base, name="robust", points=(*V, x, y, *base.points[10:]))


def labels(p: Point, delta: Q5 = DELTA) -> tuple[int, ...]:
    m = max(p.mu)
    return tuple(j for j, value in enumerate(p.mu) if m - value <= delta)


def tail_colouring(case: Case, edges: list[tuple[int, int]]) -> tuple[int, ...] | None:
    require(case.height_sq == ONE, "tail test requires unscaled heights")
    for sign in (-1, 1):
        heights = tuple(q(sign) * p.u for p in case.points)
        # Any closed or open horizontal cut has one of these traces on a finite set.
        for cut, closed in product(set(heights) | {q(1)}, (False, True)):
            mask = tuple(s > cut or (closed and s == cut) for s in heights)
            if any(mask[:8]) or any(mask[i] and mask[j] for i, j in edges):
                continue
            choices = ((EXTRA,) if mask[i] else labels(p) for i, p in enumerate(case.points) if i >= 8)
            for off_base in product(*choices):
                colours = (*range(8), *off_base)
                if all(colours[i] != colours[j] for i, j in edges):
                    verify_colouring(case, colours, 9)
                    return colours
    return None


def test_robust(case: Case, edges: list[tuple[int, int]]) -> None:
    x, y = case.points[8:10]
    require(labels(x) == labels(y) == (0,), "band pair does not force a promotion")
    require(q(-1, 4) < y.u < ZERO < x.u < q(1, 4), "band pair not below both high layers")
    require(min(x.mu) < q(-1, 32) and min(y.mu) < q(-1, 32), "not in the residual")
    require({(8, 9), (12, 13), (14, 15)} <= set(edges), "missing unit pair")
    for sign, i in ((1, 12), (-1, 14)):
        require(all(q(sign) * p.u == q(1, 4) for p in case.points[i:i + 2]), "wrong layer")
    free = (8, 0, 8, 7, 8, 7, 8, 7)
    require(all(c == EXTRA or c in labels(p) for c, p in zip(free, case.points[8:], strict=True)), "bad lists")
    verify_colouring(case, (*range(8), *free), 9)
    print("robust: both lists singleton; adjusted labels + arbitrary ninth SAT")


def gates() -> Case:
    def gate(j: int, partition: frozenset[int], sign: int) -> Point:
        support = partition if j in partition else INDEX - partition
        return Point(tuple(q(103, 335) if k == j else q(-6, 67) if k in support else q(161, 670)
                           for k in range(8)), q(26 * sign, 67))

    top = (layer(TOP, 1), layer(INDEX - TOP, 1))
    bottom = (layer(BOTTOM, -1), layer(INDEX - BOTTOM, -1))
    negative = tuple(gate(j, TOP, -1) for j in range(8))
    positive = tuple(gate(j, BOTTOM, 1) for j in range(8))
    return Case("gates", (*V, *top, *bottom, *negative, *positive), ONE, False)


def test_gates() -> None:
    case = gates()
    edges = set(graph(case))
    require({(8, 9), (10, 11)} <= edges, "layer unit pair missing")
    for layer_start, gate_start, support in ((8, 12, TOP), (10, 20, BOTTOM)):
        require(labels(case.points[layer_start]) == tuple(sorted(support)), "bad layer lists")
        require(labels(case.points[layer_start + 1]) == tuple(sorted(INDEX - support)), "bad complement lists")
        for j in range(8):
            row = layer_start + int(j not in support)
            require((row, gate_start + j) in edges and labels(case.points[gate_start + j]) == (j,), "bad gate")
    require(all(p.u == q(-26, 67) for p in case.points[12:20])
            and all(p.u == q(26, 67) for p in case.points[20:]), "wrong gate levels")
    require(min(case.points[12].mu) == min(case.points[20].mu) == q(-6, 67), "wrong outward minimum")
    worst = max(d2(case, p, z) for p, z in combinations(case.points[12:], 2))
    require(worst == q(438838, 448900), "wrong gate distance bound")
    free = (*range(8), 0, 4, 0, 2, *((EXTRA,) * 16))
    verify_colouring(case, free, 9)
    bad = replace(case.points[12], u=q(-2, 5))
    malformed = replace(case, points=(*case.points[:12], bad, *case.points[13:]))
    check_rejection(malformed, None, "bad distance² (8, 12)")
    print(f"gates: {len(case.points)} points, {len(edges)} unit pairs; ninth must span ≥52/67; unrestricted SAT")


def test_repair() -> None:
    tail = (layer(TOP, 1), layer(INDEX - TOP, 1))
    y = Point(tuple(q(1, 2) if j in (0, 4) else ZERO for j in range(8)), q(-1, 2))
    z = Point(tuple(q(9999, 10000) * a + q(1, 10000) * v for a, v in zip(y.mu, V[0].mu, strict=True)),
              y.u * q(9999, 10000))
    case = Case("repair", (*V, *tail, y, z), ONE, False)
    edges = set(graph(case))
    require({(8, 9), (8, 10), (9, 10)} <= edges, "no repair triangle")
    require(z.mu[0] > max(z.mu[1:]) and d2(case, y, z) < q(1, 1000**2), "no strictly non-nearest patch point")
    verify_colouring(case, (*range(8), 0, 8, 4, 4), 9)
    print("repair: outward complementary tail and lower endpoint triangle; non-nearest patch works")


def main() -> None:
    for case in (rigid(), robust()):
        edges = graph(case)
        result = tail_colouring(case, edges)
        verdict = "SAT" if result is not None else "UNSAT"
        print(f"{case.name}: {len(case.points)} points, {len(edges)} unit pairs; tail + near-max {verdict}")
        if case.name == "robust":
            require(result is None, "tail obstruction failed")
            test_robust(case, edges)
        else:
            require(result is not None, "old rigid example should admit the repair")
    test_gates()
    test_repair()


if __name__ == "__main__":
    main()
