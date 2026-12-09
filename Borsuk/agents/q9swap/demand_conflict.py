"""Exact opposite demands on one real component; not a full batch obstruction."""

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

from replay import ANCHORS, require, swap

Coord = tuple[tuple[Q, ...], Q]
LEFT, RIGHT, LOAN = 8, 9, 12
PATCH = (8, 9, 10, 11)


def sample() -> dict[int, Coord]:
    """Two complementary four-sites and the three low two-sites."""
    points = {i: (tuple(Q(j == i) for j in ANCHORS), Q(0)) for i in ANCHORS}
    for i, support, s in (
        (8, {0, 2, 4, 6}, 1),
        (9, {1, 3, 5, 7}, 1),
        (13, {0, 1, 4, 5}, -1),
    ):
        points[i] = (tuple(Q(3 if j in support else -1, 8) for j in ANCHORS), Q(s, 4))
    for i, pair in ((10, {0, 3}), (11, {1, 2}), (LOAN, {4, 5})):
        points[i] = (tuple(Q(j in pair, 2) for j in ANCHORS), Q(-1, 2))
    return points


def d2(x: Coord, y: Coord) -> Q:
    """Squared Euclidean distance in simplex coordinates."""
    mu, s = x
    nu, t = y
    return sum((a - b) ** 2 for a, b in zip(mu, nu, strict=True)) / 2 + (s - t) ** 2


def main() -> None:
    """Check the exact pinned rule, two demands, and their contrasting repairs."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    points = sample()
    if argv[1:]:
        del points[LOAN]
    labels = {v: mu.index(max(mu)) for v, (mu, _) in points.items()}
    edges: set[tuple[int, int]] = set()
    for i, j in combinations(sorted(points), 2):
        d = d2(points[i], points[j])
        require(0 < d <= Q(3, 4) or d == 1, "noncontact distance out of range")
        if d == 1:
            edges.add((i, j))
    for sgn in (-1, 1):
        require(
            all(sum(mu) == 1 and sgn * s >= Q(-1, 2) for mu, s in points.values()),
            "invalid height or affine coordinates",
        )
        require(
            any(sgn * s < Q(1, 4) and min(mu) < Q(-1, 32) for mu, s in points.values()),
            "not residual in one orientation",
        )
    active = {v for i, j in edges if labels[i] == labels[j] for v in (i, j)}
    require(active == set(PATCH), "wrong active patch")
    frozen = {v: c for v, c in labels.items() if v not in active}
    want = {LEFT: 4, RIGHT: 5, 10: 8, 11: 8}
    demands = {
        want[x] == 4 for x in (LEFT, RIGHT) if LOAN in frozen and (x, LOAN) in edges
    }
    require(demands == {False, True}, "the two demands no longer meet")
    require(frozen[LOAN] == 4, "wrong singleton label")
    for x, c in ((LEFT, 4), (RIGHT, 5)):
        ext = frozen.copy()
        if c == 4:
            require(swap(ext, edges, LOAN, 5) == {LOAN}, "not an unpinned singleton")
        col = ext | {LEFT: 0, RIGHT: 1, 10: 8, 11: 8, x: c}
        require(
            all(col[i] != col[j] for i, j in edges), "single release does not extend"
        )
    col = {**frozen, LOAN: 8} | want
    require(all(col[i] != col[j] for i, j in edges), "alternate reserve repair fails")
    print(f"{len(points)} points, {len(edges)} unit edges.", end=" ")
    print("Opposite demands on singleton 12. Both isolated choices extend.")


if __name__ == "__main__":
    main()
