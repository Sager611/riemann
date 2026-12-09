"""Independent exact replay of the inherited 28-point gate witness."""

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

Point = tuple[tuple[Q, ...], Q]
INDEX = frozenset(range(8))
S = frozenset(range(4))
A = frozenset((0, 1, 4, 5))
RESERVE = 8


def _layer(support: frozenset[int], sign: int) -> Point:
    return tuple(Q(3, 8) if i in support else -Q(1, 8) for i in range(8)), Q(sign, 4)


def _gate(j: int, support: frozenset[int], sign: int) -> Point:
    return (
        tuple(
            Q(103, 335) if i == j else -Q(6, 67) if i in support else Q(161, 670)
            for i in sorted(INDEX)
        ),
        Q(26 * sign, 67),
    )


def _d2(x: Point, y: Point) -> Q:
    diff = sum(((a - b) ** 2 for a, b in zip(x[0], y[0], strict=True)), Q(0))
    return diff / 2 + (x[1] - y[1]) ** 2


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _main() -> None:
    supports = (S, INDEX - S, A, INDEX - A)
    signs = (1, 1, -1, -1)
    vertices = tuple((tuple(Q(i == j) for i in range(8)), Q(0)) for j in range(8))
    layers = tuple(_layer(r, sign) for r, sign in zip(supports, signs, strict=True))
    specs = tuple((k, j) for k, r in enumerate(supports) for j in sorted(r))
    gates = tuple(_gate(j, supports[k], -signs[k]) for k, j in specs)
    points = vertices + layers + gates
    pairs = {
        (i, j): _d2(points[i], points[j])
        for i, j in combinations(range(len(points)), 2)
    }
    _require(all(sum(p) == 1 for p, _ in points), "wrong barycentric sums")
    _require(max(pairs.values()) == 1, "wrong witness diameter")
    _require(pairs[8, 9] == pairs[10, 11] == 1, "missing complementary edges")
    for i, (k, j) in enumerate(specs, 12):
        p, _ = points[i]
        _require(pairs[8 + k, i] == 1, "missing gate edge")
        gap = p[j] - max(p[t] for t in INDEX - {j})
        _require(gap == Q(9, 134), "wrong gate deficit")
    chosen = (0, 4, 0, 2)
    narrow = (
        *range(8),
        *chosen,
        *(min(INDEX - supports[k] - set(chosen)) for k, _ in specs),
    )
    wide = (*range(8), *chosen, *((RESERVE,) * 16))
    nearest = (*range(8), *chosen, *(j for _, j in specs))
    marked = {j for (i, j), d in pairs.items() if d == 1 and nearest[i] == nearest[j]}
    _require(marked == {12, 16, 20, 24}, "unexpected marked gates")
    patch = tuple(RESERVE if i in marked else j for i, j in enumerate(nearest))
    _require(
        all(max(points[i][0]) == points[i][0][j] for i, j in enumerate(chosen, 8)),
        "wrong layer label",
    )
    _require(
        all(
            max(p) - p[j] <= Q(9, 134) for (p, _), j in zip(points, narrow, strict=True)
        ),
        "excess deficit",
    )
    if argv[1:] == ["--mutate"]:
        wide = (*wide[:12], narrow[8], *wide[13:])
    for name, labels in (
        ("8 colours at deficit 9/134", narrow),
        ("9 colours at deficit 0", wide),
        ("active-only repair", patch),
    ):
        worst = max(d for (i, j), d in pairs.items() if labels[i] == labels[j])
        _require(worst < 1, f"{name}: monochromatic unit edge")
        print(f"{name}: max squared diameter {worst}")


if __name__ == "__main__":
    _main()
