"""Exact gate release at every sufficiently high eligible threshold."""

from collections.abc import Callable, Iterable
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil
from pathlib import Path
from sys import path

path.insert(0, str(Path(__file__).resolve().parent.parent / "q9res"))
import patch_block as p

Edge = tuple[int, int]
Edges = set[Edge]
ANCHORS = range(8)
RESERVE = 8


def require(ok: bool, why: str) -> None:
    """Fail closed, also under -O."""
    if not ok:
        raise ValueError(why)


def witness(
    rows: str = p.ROWS,
    contact: Callable[[p.Box, int, tuple[int, ...]], p.Box] = p._line_contact,
) -> tuple[list[p.Box], list[int], dict[tuple[int, int], int], Edges, Q]:
    """Validate exact contacts and bound every nonedge."""
    surds = p._surds()
    points = p._core_boxes(surds)
    require(all(sum(mu) == 1 for mu, _ in surds), "invalid core barycentrics")
    for start in (8, 12):
        for k in range(4):
            mu, (a, b) = surds[start + k]
            turned = tuple(mu[i] for i in p.TURN), (-a, -b)
            require(turned == surds[start + (k + 1) % 4], "invalid contact orbit")
    labels = [*ANCHORS, *p.LABELS, *p.LABELS]
    targets: list[int | None] = [None] * len(points)
    blockers: dict[tuple[int, int], int] = {}
    for row in rows.splitlines():
        target, label, *endpoint = map(int, row.split())
        require(
            target in (8, 12) and label in ANCHORS and len(endpoint) == 9, "bad row"
        )
        y = contact(points[target], label, tuple(endpoint))
        for t in range(target, target + 4):
            require((t, label) not in blockers, "duplicate blocker")
            blockers[t, label] = len(points)
            labels.append(label)
            targets.append(t)
            points.append(y)
            y, label = p._turn(y), p.TURN.index(label)
    p._height_bound(points)
    for x, j in zip(points, labels, strict=True):
        require(
            x[j][0] > max(x[k][1] for k in ANCHORS if k != j), "invalid nearest label"
        )
    edges, _ = p._check_pairs(surds, points, labels, targets)
    p._lower_bound_for_prism()
    planned = {(a, j) for a in range(8, 16) for j in ANCHORS if j != labels[a]}
    require(set(blockers) == planned, "incorrect deletions")
    upper = max(
        p._d2(points[i], points[j])[1]
        for i, j in combinations(range(len(points)), 2)
        if (i, j) not in edges
    )
    require(upper < 1, "unseparated near-threshold nonedge")
    return points, labels, blockers, edges, upper


def lists(
    vertices: set[int], labels: list[int], edges: Edges
) -> tuple[tuple[int, ...], tuple[tuple[int, ...], ...]]:
    """Recompute the patch and actual lists on the induced graph."""
    active = {
        v
        for i, j in edges
        if i in vertices and j in vertices and labels[i] == labels[j]
        for v in (i, j)
    }
    frozen = vertices - active
    domains = {v: {*ANCHORS, RESERVE} for v in active}
    for i, j in edges:
        if i in active and j in frozen:
            domains[i].discard(labels[j])
        if j in active and i in frozen:
            domains[j].discard(labels[i])
    order = tuple(sorted(active))
    return order, tuple(tuple(sorted(domains[v])) for v in order)


def extension(vertices: set[int], labels: list[int], edges: Edges) -> bool:
    """Test all active assignments without any exterior move."""
    order, domains = lists(vertices, labels, edges)
    local = tuple(
        (order.index(i), order.index(j)) for i, j in edges if i in order and j in order
    )
    return any(all(c[i] != c[j] for i, j in local) for c in product(*domains))


def swap(
    labels: dict[int, int], edges: Iterable[Edge], seed: int, give: int
) -> set[int]:
    """Swap the exterior component of seed, rejecting pinned components."""
    take = labels[seed]
    require(take != give, "not two colours")
    eligible = {v for v, c in labels.items() if c in (take, give)}
    component = {seed}
    links = tuple((i, j) for i, j in edges if i in eligible and j in eligible)
    while True:
        grown = component | {v for e in links if component.intersection(e) for v in e}
        if grown == component:
            break
        component = grown
    require(not component.intersection(ANCHORS), "pinned anchor in component")
    for v in component:
        labels[v] = give if labels[v] == take else take
    return component


def main() -> None:
    """Replay the first discriminating test."""
    points, labels, blockers, edges, upper = witness()
    vertices = set(range(len(points)))
    active, domains = lists(vertices, labels, edges)
    require(active == tuple(range(8, 16)), "different active patch")
    require(
        domains == tuple((labels[v], RESERVE) for v in active), "different frozen lists"
    )
    require(not extension(vertices, labels, edges), "inherited failure absent")
    require(
        all(extension(vertices - {v}, labels, edges) for v in vertices - set(ANCHORS)),
        "not inclusion-minimal relative to the anchors",
    )
    frozen = {v: labels[v] for v in vertices if v not in active}
    for gate, give in ((12, 3), (13, 5)):
        seed = blockers[gate, give]
        require(swap(frozen, edges, seed, labels[gate]) == {seed}, "not singleton")
        print(f"gate {gate}: blocker {seed} {give}->{labels[gate]}")
    final = frozen | dict(zip(active, (0, 4, 8, 8, 3, 5, 6, 2), strict=True))
    require(all(final[i] != final[j] for i, j in edges), "invalid extension")
    print(f"{len(points)} points, {len(edges)} edges.", end=" ")
    print("Frozen failure is deletion-minimal off anchors.")
    print("Two anchor-fixed base swaps extend.", end=" ")
    print(f"Nonedges d² <= {ceil(10**9 * upper)}/10^9")


if __name__ == "__main__":
    main()
