"""Check relocated prototypes and all radius-R unit-sphere arcs around them."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil
from pathlib import Path
from sys import argv

from replay import ANCHORS, extension, lists, p, require, swap, witness

R = Q(1, 10**7)
CAP = Q(47, 50)
UNIT_ONLY = Q(99999, 100000)


def line_contact(x: p.Box, j: int, endpoint: tuple[int, ...]) -> p.Box:
    """Enclose the unique positive contact from anchor j."""
    z = tuple(Q(n, 10**8) for n in endpoint)
    require(len(z) == 9 and sum(z[:8]) == 1, "bad coordinates")
    origin = tuple(Q(i == j) for i in range(9))
    delta = tuple(b - a for a, b in zip(origin, z, strict=True))

    def on_line(t: Q) -> tuple[Q, ...]:
        return tuple(a + t * b for a, b in zip(origin, delta, strict=True))

    def distance(t: Q) -> p.Interval:
        return p._d2(x, p._point_box(on_line(t)))

    lo, hi = Q(0), Q(1)
    require(distance(lo)[1] < 1 < distance(hi)[0], "bad root bracket")
    for _ in range(44):
        mid = (lo + hi) / 2
        lower, upper = distance(mid)
        if upper < 1:
            lo = mid
        else:
            require(lower > 1, "unseparated bisection sign")
            hi = mid
    return tuple(
        (min(a, b), max(a, b)) for a, b in zip(on_line(lo), on_line(hi), strict=True)
    )


def main() -> None:
    """Validate all distances, arc slack and graph checks."""
    rows = (
        Path(__file__)
        .with_name("relocated.tsv")
        .read_text(encoding="utf-8")
        .splitlines()
    )
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    if argv[1:]:
        rows.pop()
    points, labels, blockers, edges, upper = witness("\n".join(rows), line_contact)
    n = len(points)
    for v in range(16, n):
        b, j = points[v], labels[v]
        require(
            -Q(1, 2) + R < b[-1][0] <= b[-1][1] < Q(1, 2) - R, "pole cutoff not stable"
        )
        require(
            b[j][0] - max(b[k][1] for k in ANCHORS if k != j) > 2 * R, "unstable label"
        )
    require(4 * R**2 < CAP and 0 < R < Q(1, 4), "invalid arc radius")
    bu = Q(0)
    for i, j in combinations(range(n), 2):
        if j < 16 or (i, j) in edges:
            continue
        lo, hi = p._d2(points[i], points[j])
        require(lo > 4 * R**2, "possible overlap of displaced points")
        if i >= 16 or labels[i] == labels[j]:
            require(hi + 5 * R < CAP, "unanchored exterior edge or unstable active set")
        if i >= 16:
            bu = max(hi + 5 * R, bu)
    require(upper + 5 * R < UNIT_ONLY, "high threshold would see a noncontact")

    full = set(range(n))
    active, _ = lists(full, labels, edges)
    require(active == tuple(range(8, 16)), "wrong patch")
    require(not extension(full, labels, edges), "frozen failure absent")
    require(
        all(extension(full - {v}, labels, edges) for v in full - set(ANCHORS)),
        "not deletion-minimal at high thresholds",
    )
    exterior = {v: labels[v] for v in full if v not in active}
    seed = blockers[12, 3]
    require(swap(exterior, edges, seed, 0) == {seed}, "wrong release component")
    found = exterior | dict(zip(active, (0, 4, 8, 8, 3, 8, 6, 2), strict=True))
    require(all(found[i] != found[j] for i, j in edges), "invalid one-group repair")
    control = [*ANCHORS, 0, 4, 6, 2, 3, 5, 3, 5] + [0] * len(blockers)
    for (x, _), v in blockers.items():
        control[v] = int(control[x] == 0)
    require(
        all(control[i] != control[j] for i, j in edges), "invalid eight-colour control"
    )
    print(f"{n} prototypes, {len(edges)} unit edges.", end=" ")
    print(f"Blocker arcs d² <= {ceil(10**9 * bu)}/10^9")
    print("All eligible thresholds: frozen blockers, unpinned swaps singleton.")
    print("High thresholds: one whole-group repair, deletion-minimal for m-1 swaps.")


if __name__ == "__main__":
    main()
