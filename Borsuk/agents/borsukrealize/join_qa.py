"""Check theorem hypotheses on pinned graphs and a sharp rational-metric control."""

from fractions import Fraction
from itertools import combinations, product

from link_replay import Edge, clique, fixtures, require

X = tuple(range(3, 8))
Y = tuple(range(8, 19))
T = (0, 1, 2)
VX = {(i, j) for i, j in combinations(X, 2) if j - i in (2, 3)}
XY = set(product(X, Y))


def hypothesis_failure(edges: set[Edge]) -> str | None:
    if not edges >= VX:
        return "cycle"
    if not edges >= XY:
        return "join"
    if any(not (set(combinations(w, 2)) & edges) for w in combinations(Y, 3)):
        return "odd block alpha"
    for block in (X, Y):
        prescribed = VX if block == X else edges
        ports = [tuple(v for v in block if (t, v) not in edges) for t in T]
        if any(not (set(combinations(s, 2)) <= prescribed) for s in ports):
            return "port clique"
        if len(set().union(*map(set, ports))) != sum(map(len, ports)):
            return "disjoint ports"
        if block == Y and min(map(len, ports)) > 1:
            return "singleton port"
    return None


def metric_control() -> None:
    """Exact realization of both prescribed witnesses minus labels 1 and 2."""
    positions = {
        0: 3,  # Y singleton
        **dict(zip(X, (0, 0, 1, 1, 2), strict=True)),
        **dict(zip(Y, (8, 7, 7, 6, 6, 3, 4, 4, 5, 5, 8), strict=True)),
    }
    # Regular 8-simplex, exact squared distances; use an anchor at position 0.
    d2 = {
        (i, j): Fraction(a != b)
        for i, a in positions.items()
        for j, b in positions.items()
    }
    unique = [3, 5, 7, 13, 14, 16, 18, 9, 11]
    o, *u = unique
    gram = [[(d2[o, i] + d2[o, j] - d2[i, j]) / 2 for j in u] for i in u]
    pivots: list[Fraction] = []
    for j in range(len(u)):
        pivot = gram[j][j]
        require(pivot > 0, "positive LDL pivot")
        pivots.append(pivot)
        for a in range(j + 1, len(u)):
            for b in range(j + 1, len(u)):
                gram[a][b] -= gram[a][j] * gram[j][b] / pivot
    require(len(pivots) == 8 and max(d2.values()) == 1, "diameter and affine rank")
    for _, _, edges, _ in fixtures()[:2]:
        require(
            all(d2[e] == 1 for e in edges if e[0] in positions and e[1] in positions),
            "all prescribed edges in both partial witnesses",
        )
    require(d2[3, 7] == 1, "former stress pivot becomes unit")
    require([j for j in Y if d2[0, j] == 0] == [13], "active singleton")
    rest = [j for j in Y if j != 13]
    require(all(sum(d2[i, j] == 0 for j in rest) == 2 for i in rest), "five pairs")
    require(
        len(clique(0, 9)) == sum(d2[i, j] == 1 for i, j in combinations(unique, 2)),
        "simplex control",
    )
    print(
        "both minus 1,2: diameter 1, rank 8, pivot (3,7) unit, singleton 13 active, five pairs"
    )


def main() -> None:
    for name, n, e, _ in fixtures()[:2]:
        require(n == 19 and hypothesis_failure(e) is None, f"{name} hypothesis")
        print(f"{name}: d=8 theorem hypotheses pass")
    base = fixtures()[0][2]
    negatives = [
        (base - {(3, 5)}, "cycle"),
        (base - {(3, 8)}, "join"),
        (base - {(8, 10)}, "odd block alpha"),
        (base - {(0, 4)}, "port clique"),
        (base - {(1, 13)}, "disjoint ports"),
        (base - {(0, 10), (1, 11)}, "singleton port"),
    ]
    for e, expected in negatives:
        observed = hypothesis_failure(e)
        require(observed == expected, f"expected {expected!r}, saw {observed!r}")
    print("six deliberately broken graph hypotheses rejected")
    metric_control()


if __name__ == "__main__":
    main()
