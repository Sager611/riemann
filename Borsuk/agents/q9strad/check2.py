"""Wave 2: adversarial tests of adaptive near-max labels."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

from check import ONE, V, ZERO, Case, Point, Q5, graph, q, require, rigid, verify_colouring

DELTA = q(1, 16)
EXTRA = 8


def robust() -> Case:
    a, b, gap = F(12, 25), F(29, 64), F(1, 14)
    scale = 1 / (F(1, 4) + a * a + F(3, 2) * a * b + F(15, 16) * b * b)
    h = F(1, 2) - scale / 4

    def point(support: frozenset[int], contrast: F, height: F) -> Point:
        mu = tuple(Q5(F(1, 8) + contrast * (int(i in support) - F(len(support), 8))
                      + gap * (int(i == 0) - F(1, 8))) for i in range(8))
        return Point(mu, Q5(height))

    x = point(frozenset((0, 1, 2, 3)), scale * a, h)
    y = point(frozenset((0, 4, 5, 6, 7)), scale * b, -h)
    return replace(rigid(), name="robust", points=(*V, x, y, *rigid().points[10:]))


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


def main() -> None:
    for case in (rigid(), robust()):
        edges = graph(case)
        result = tail_colouring(case, edges)
        print(f"{case.name}: {len(case.points)} points, {len(edges)} unit pairs; tail + near-max {'SAT' if result else 'UNSAT'}")
        if case.name == "robust":
            require(result is None, "tail obstruction failed")
            test_robust(case, edges)


if __name__ == "__main__":
    main()
