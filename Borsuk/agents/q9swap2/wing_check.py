"""Exact constants and two-sided attachment test for the gate-hull extension."""

# ruff: noqa: INP001, T201

from fractions import Fraction as Q
from itertools import combinations
from sys import argv
from typing import NamedTuple, TypeAlias

from gate_hull import (
    BASE,
    RAY,
    RESERVE,
    T2,
    B,
    C,
    Point,
    Site,
    check_geometry,
    dist_cmp,
    proper,
    ray,
    require,
    sign,
)
from gate_hull import sites as hull_sites

GAP = Q(999, 1000)
A_LO, A_HI = Q(33, 100), Q(35, 100)
H_LO, H_HI = Q(24, 100), Q(241, 1000)
S_LO, S_HI = Q(36, 100), Q(40, 100)
COUNT, FAR_COUNT, FROZEN = 34, 90, (7, 6)
Group: TypeAlias = frozenset[int]
Edge: TypeAlias = tuple[int, int]


class Attachment(NamedTuple):
    """Five maxima and physical height sign of one new exact site."""

    high: Group
    wing: int


def check_constants() -> None:
    """Check the same-sign gate lemma and root bracketing."""
    k = GAP - (Q(11, 16) + C * C / 2 - C / 4)
    cap, shift = Q(2, 25), Q(3, 200)
    mass = (k + cap) / C
    require(
        k > C
        and 6 * C - 1 == 2 * B
        and (k - C) / (2 * B) > shift
        and mass > 1
        and mass * mass / 2 + (mass - 1) ** 2 / 6 > 1 - 2 * cap
        and mass / 2 > 7 * cap
        and 1 + (1 - 2 * B) * cap - 2 * (1 - B) * shift < GAP,
        "same-wing gate bound fails",
    )
    require(
        sign(-B - H_LO, Q(1)) > 0 and sign(-B - H_HI, Q(1)) < 0 and H_LO**2 > C * C / 2,
        "bad layer height or root slope",
    )

    def height(a: Q, h: Q) -> Q:
        return (h * h - C * C / 2 + 3 * (1 - C) * a / 4) / (2 * (B - h))

    def gate_d2(a: Q, h: Q) -> Q:
        s = height(a, h)
        return (
            Q(1, 4) + C * C / 2 + Q(15, 16) * a * a + s * s + 3 * C * a / 4 + 2 * B * s
        )

    require(
        gate_d2(A_LO, H_HI) < 1 < gate_d2(A_HI, H_LO)
        and S_LO < height(A_LO, H_LO) <= height(A_HI, H_HI) < S_HI,
        "bad attachment root bracket",
    )
    require(
        max(
            Q(15, 16) * A_HI**2 + S_HI**2 + Q(7, 16) + 5 * A_HI / 8,
            1 - A_LO / 2,
            1 - 4 * H_LO * S_LO,
            1 - C * A_LO,
            1 - 4 * B * S_LO,
            A_HI**2 + 4 * S_HI**2,
        )
        <= GAP
        and gap_to_ray_is_safe(),
        "noncontact or ray gap fails",
    )


def gap_to_ray_is_safe() -> bool:
    """Apply a squared distance tolerance to both ray moves."""
    return GAP + 5 * RAY < T2 < (1 - 2 * RAY) ** 2


def old_graph(
    original: tuple[Site, ...],
    *,
    mutate: bool,
) -> tuple[list[Point], list[int], set[Edge]]:
    """Exact far graph, with every old ray tied to its parent prototype."""
    anchors = len(BASE)

    def gate(wing: int, group: Group) -> int:
        return next(
            i
            for i, z in enumerate(original)
            if z.kind == "gate" and z.wing == wing and z.group == group
        )

    a, b = gate(1, frozenset({2, 3})), gate(-1, frozenset({1, 3}))
    c, d = gate(-1, frozenset({0, 2})), gate(1, frozenset({0, 1}))
    spec = [(a, 1), (b, 2), (d, FROZEN[1])]
    if not mutate:
        spec.append((c, FROZEN[0]))
    points = [z.x for z in original]
    points.extend(ray(original[i].x, j, RAY) for i, j in spec)
    parents = [*range(len(original)), *(i for i, _ in spec)]
    far: set[Edge] = set()
    for (i, x), (j, y) in combinations(enumerate(points), 2):
        require(sum(x.mu) == 1 and dist_cmp(x, y, Q(0)) > 0, "bad old sites")
        require(dist_cmp(x, y, Q(1)) <= 0, "old sites incompatible")
        unit = dist_cmp(original[parents[i]].x, original[parents[j]].x, Q(1)) == 0
        require((dist_cmp(x, y, T2) > 0) == unit, "incorrect old lifting")
        if unit:
            far.add((i, j))
    require([p.label for p in points[:anchors]] == list(BASE), "wrong anchors")
    return points, parents, far


def contact(z: Site, x: Attachment) -> bool:
    """Identify unit pairs by the root-matched distance polynomials."""
    if z.kind == "layer":
        return x.wing == -z.wing and len(z.x.high & x.high) == 1
    return z.kind == "gate" and x.wing == z.wing and z.group <= x.high


def wing_colouring(
    old: list[int],
    roles: list[Site],
    active: set[int],
    added: tuple[int, int],
    wing: int,
) -> dict[int, int]:
    """Apply the default layer loan and common-wing reserve."""
    labels = dict(enumerate(old))
    for i, z in enumerate(roles):
        if i in active and z.kind == "layer":
            labels[i] = min(z.group)
        if i in active and z.kind == "gate" and z.wing == -wing:
            labels[i] = RESERVE
    y = added[0 if wing < 0 else 1]
    if y in active:
        labels[y] = RESERVE
    return labels


def check_colours(
    original: tuple[Site, ...],
    points: list[Point],
    parents: list[int],
    far: set[Edge],
    added: tuple[int, int],
) -> None:
    """Check both repairs, actual lists, reciprocity, and an unrestricted comparator."""
    old = [*(p.label for p in points), 0, 0]
    vertices = set(range(len(old)))
    active = {v for i, j in far if old[i] == old[j] for v in (i, j)}
    exterior = vertices - active
    deleted = {
        v: {
            old[w]
            for i, j in far
            for u, w in ((i, j), (j, i))
            if u == v and w in exterior
        }
        for v in added
    }
    require(
        deleted == {v: {j} for v, j in zip(added, FROZEN, strict=True)},
        "wrong actual deletions",
    )
    require(
        len(old) == COUNT and len(far) == FAR_COUNT and set(added) <= active,
        "wrong active fixture",
    )
    roles = [original[j] for j in parents]
    for wing in (-1, 1):
        before = wing_colouring(old, roles, active, added, wing)
        other = added[0 if wing > 0 else 1]
        clashes = [(i, j) for i, j in sorted(far) if before[i] == before[j]]
        require(len(clashes) == 1 and clashes[0][1] == other, "wrong loan conflict")
        layer, _ = clashes[0]
        u = roles[layer]
        require(layer in active and u.kind == "layer", "conflict not an active layer")
        require(before[layer] < max(u.group), "missing alternate low label")
        require(not proper(far, before | {other: RESERVE}), "reserve not blocked")
        reduced = {(i, j) for i, j in far if other not in (i, j)}
        rem = {v for i, j in reduced if old[i] == old[j] for v in (i, j)}
        require(
            proper(reduced, wing_colouring(old, roles, rem, added, wing)),
            "conflict remains after removing the attacking addition",
        )
        for colour in (
            before | {layer: max(u.group)},
            before | dict.fromkeys(added, 4),
        ):
            require(proper(far, colour), "active loan does not repair")
            for p in combinations(BASE, 2):
                require(
                    all(
                        colour[i] == old[i]
                        or (colour[i] in p and old[i] in p and i not in BASE)
                        for i in exterior
                    )
                    and all(
                        (colour[i] == old[j]) == (colour[j] == old[i])
                        for i, j in far
                        if i in exterior and j in exterior
                    )
                    and all(colour[i] == i for i in BASE),
                    "batch reciprocity or pin failure",
                )
    ordinary = dict(enumerate(old))
    for i, par in enumerate(parents):
        z = original[par]
        if z.kind == "gate":
            ordinary[i] = 4 if z.wing > 0 else 5
    ordinary.update(dict.fromkeys(added, 6))
    require(
        proper(far, ordinary) and set(ordinary.values()) <= set(BASE),
        "ordinary eight-colouring fails",
    )
    print(
        f"{COUNT} points, {len(far)} far edges, 2 frozen deletions; "
        "both wings repair for all 28 pairs; free 8-colourable",
    )


def main() -> None:
    """Check the two five-support attachments; mutant drops a frozen deletion."""
    require(argv[1:] in ([], ["--mutate"]), "unknown argument")
    check_constants()
    original = hull_sites()
    check_geometry(original)
    points, parents, far = old_graph(original, mutate=bool(argv[1:]))
    left = Attachment(frozenset({0, 2, 3, 6, 7}), -1)
    right = Attachment(frozenset({0, 1, 3, 6, 7}), 1)
    require(
        len(left.high) == len(right.high) == len(BASE) - 3
        and len(left.high & right.high) == len(BASE) // 2
        and min(left.high) == min(right.high) == 0,
        "bad joint distance or maxima",
    )
    added = (len(points), len(points) + 1)
    for i, y in zip(added, (left, right), strict=True):
        unit = [z for z in original if contact(z, y)]
        require(
            sorted(z.kind for z in unit) == ["gate", "layer"],
            "wrong exact contacts",
        )
        far.update((j, i) for j, p in enumerate(parents) if contact(original[p], y))
    check_colours(original, points, parents, far, added)


if __name__ == "__main__":
    main()
