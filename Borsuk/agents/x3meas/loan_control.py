"""Four-patch failure of a fixed loan fan repaired by adding one trigger."""

# ruff: noqa: INP001
from itertools import combinations, product
from sys import argv, stdout

from fans import SCALE, Direction, Point, geometry, graph, require
from loans import Fan, _colour, loan_signs, neighbours

Q = 9997 * (SCALE // 10000)
D = SCALE // 10000
PATCH: tuple[Point, ...] = (
    (-D, -D, Q, 0),  # X: owner 2
    (-D, -D, D, Q),  # Y: owner 2
    (D, 0, D - Q, -Q),  # A: owner 0
    (0, D, D - Q, -Q),  # B: owner 1
    (D, 0, Q, 0),  # V: owner 0, added trigger
)
STARTS: tuple[Direction, ...] = ((D - 2 * Q, -2 * Q), (D - 2 * Q, -2 * Q), (2 * Q, -D))
ALL = (0, 1, 2, 3, 4)
# Dot products in each plane use Gram [[1,-1/2],[-1/2,1]]/3.


def _det(a: Direction, b: Direction) -> int:
    return a[0] * b[1] - a[1] * b[0]


def _rotate60(a: Direction) -> Direction:
    return a[0] - a[1], a[0]


def _codes(indices: tuple[int, ...]) -> set[tuple[int, ...]]:
    points = tuple(PATCH[i] for i in indices)
    owners, lists = geometry(points)
    require(owners == tuple((2, 2, 0, 1, 0)[i] for i in indices), "strict owners")
    require(all(li == frozenset(ALL) for li in lists), "full actual lists")
    graph_edges = graph(points)
    expected = {
        (i, j)
        for i, j in combinations(range(len(points)), 2)
        if points[i][2:] != points[j][2:]
    }
    require(graph_edges == expected, "complete cross-bearing graph")
    adj = neighbours(graph_edges, len(points))
    masks = [[0, 0] for _ in STARTS]
    for i, (p, owner) in enumerate(zip(points, owners, strict=True)):
        a = STARTS[owner]
        b = _rotate60(a)
        c = _rotate60(b)
        t = p[2], p[3]
        left = _det(a, t) > 0 > _det(b, t)
        right = _det(b, t) > 0 > _det(c, t)
        require(left != right, "strict contact and half interiors")
        masks[owner][int(right)] |= 1 << i
    legal = set()
    for choices in product((0, 1), repeat=3):
        fans = []
        for i, (lft, rgt) in enumerate(masks):
            trigger, opposite = (rgt, lft) if choices[i] else (lft, rgt)
            active = sum(
                1 << j
                for j in range(len(points))
                if trigger >> j & 1 and adj[j] & opposite
            )
            fans.append(Fan(0, 0, (lft | rgt) ^ active, active))
        patterns = fans[0], fans[1], fans[2]
        plus = loan_signs(patterns, owners, adj, lists)
        if plus is not None:
            col = _colour(patterns, owners, plus)
            require(all(c in li for c, li in zip(col, lists, strict=True)), "loan list")
            require(all(col[i] != col[j] for i, j in graph_edges), "loan edge")
            legal.add(col)
    return legal


def main() -> None:
    """Check all halves, then every single deletion of the smaller input."""
    base = ALL[:-1]
    require(not _codes(base), "base must fail every half choice")
    full = base if "--mutate" in argv else ALL
    require((0, 2, 1, 1, 0) in _codes(full), "adding the trigger must repair")
    require(
        all(_codes(tuple(j for j in base if i != j)) for i in base),
        "all deletions repair",
    )
    stdout.write("fixed phases: 4 patches fail both halves; fifth trigger repairs\n")


if __name__ == "__main__":
    main()
