"""Exact constants for the fork exclusion and a four-addition scope test."""

# ruff: noqa: INP001, T201

from fractions import Fraction as Q
from itertools import combinations
from sys import argv
from typing import NamedTuple

from gate_hull import (
    BASE,
    RAY,
    RESERVE,
    T2,
    B,
    C,
    Pair,
    Point,
    Site,
    check_geometry,
    dist_cmp,
    proper,
    ray,
    require,
    sign,
    sites,
)

GAMMA = Q(999, 1000)
RADIUS2 = Q(6, 25)
DELETIONS = (2, 0, 1, 0)
COUNT, FAR_COUNT = 36, 98


class Sample(NamedTuple):
    """Exact point, original site, and whether it is genuinely outside the hull."""

    x: Point
    parent: Site
    added: bool = False


def check_cap() -> None:
    """Check constants of the enclosing-ball argument."""
    require(
        Q(7, 16) + Q(241, 1000) ** 2 + Q(1, 2) < GAMMA
        and sign(-B - Q(241, 1000), Q(1)) < 0
        and 4 * Q(241, 1000) < 1
        and 4 * RADIUS2 < GAMMA <= T2,
        "layer or diameter bound fails",
    )
    a = (RADIUS2 + Q(101, 400)) * Q(2, 3)
    r = Q(1, 2) - a
    k = Q(3, 16) + C * C / 2 - C / 4
    cut, high = Q(7, 20), Q(2, 5)
    q_cut, q_high = (a + 3 * t / 10 for t in (cut, high))
    m_cut = (2 * q_cut - 2 * high**2) / (1 - 8 * (q_cut - Q(1, 2)))
    require(
        q_high + k + C * (Q(1, 8) + q_high - Q(1, 2)) + 2 * B * high > 1
        and q_cut + k + C * (m_cut + q_cut - Q(1, 2)) + 2 * B * cut > 1,
        "outer gate tests fail",
    )
    require(
        r - 3 * cut / 10 > 0
        and 8 * r * r - 2 * a + (Q(2, 5) + 16 * r / 5) * cut + Q(8, 25) * cut * cut < 0,
        "moment contradiction fails",
    )


def fixture(*, mutate: bool) -> tuple[Sample, ...]:
    """Four outward layer rays, each activated by a retained gate ray."""
    old = sites()
    check_geometry(old)
    out = [Sample(s.x, s) for s in old]
    for i, (wing, low, neutral) in enumerate(
        (
            (1, frozenset({0, 1}), frozenset({4, 5})),
            (1, frozenset({2, 3}), frozenset({6, 7})),
            (-1, frozenset({0, 2}), frozenset({4, 5})),
            (-1, frozenset({1, 3}), frozenset({6, 7})),
        ),
    ):
        lay = next(
            s
            for s in old
            if s.kind == "layer"
            and (s.wing, s.group, s.neutral) == (wing, low, neutral)
        )
        gate = next(
            s for s in old if s.kind == "gate" and (s.wing, s.group) == (wing, low)
        )
        j = min(neutral)
        x = ray(lay.x, j, RAY)
        u, v = x.height
        y = Point(x.mu, (u - wing * RAY, v))
        require(
            y.label == j and sign(wing * y.height[0], wing * y.height[1]) > 0,
            "wrong outward sign or label",
        )
        require(
            all(sum(s.x.mu[k] for k in lay.x.high) <= 1 for s in old if s != lay)
            and sum(y.mu[k] for k in lay.x.high) == (3 - RAY) / 2
            and B < 1,
            "outside-hull comparison fails",
        )
        if not (mutate and i == 0):
            out.append(Sample(ray(gate.x, j, RAY), gate))
        out.append(Sample(y, lay, added=True))
    return tuple(out)


def graph(data: tuple[Sample, ...]) -> set[Pair]:
    """Verify every squared distance and the far graph of parents."""
    far: set[Pair] = set()
    for (i, x), (j, y) in combinations(enumerate(data), 2):
        require(dist_cmp(x.x, y.x, Q(0)) > 0, "coincident sites")
        require(dist_cmp(x.x, y.x, Q(1)) <= 0, f"inadmissible pair {i}, {j}")
        edge = dist_cmp(x.x, y.x, T2) > 0
        require(
            edge == (dist_cmp(x.parent.x, y.parent.x, Q(1)) == 0),
            "wrong far graph",
        )
        if edge:
            far.add((i, j))
    return far


def activity(data: tuple[Sample, ...], far: set[Pair]) -> set[int]:
    """Compute activity afresh on the supplied edge set."""
    return {w for i, j in far if data[i].x.label == data[j].x.label for w in (i, j)}


def colour(
    data: tuple[Sample, ...],
    active: set[int],
    wing: int,
    *,
    free: bool,
) -> dict[int, int]:
    """Use the fixed wing reserve or release all layer loans."""
    out = {i: z.x.label for i, z in enumerate(data)}
    for i in active:
        z = data[i]
        s = z.parent
        if s.kind == "gate" and s.wing == -wing:
            out[i] = RESERVE
        if s.kind == "layer":
            if free or not z.added:
                out[i] = min(s.group)
            elif s.wing == wing:
                out[i] = RESERVE
    return out


def check_scope(data: tuple[Sample, ...], far: set[Pair]) -> None:
    """Reject the fixed recipe on both wings, not arbitrary active relabelling."""
    active = activity(data, far)
    added = tuple(i for i, z in enumerate(data) if z.added)
    require(set(added) <= active, "missing activation of a fresh layer")
    require(len(data) == COUNT and len(far) == FAR_COUNT, "wrong scope graph size")
    exterior = set(range(len(data))) - active
    deletes = {
        i: {
            data[v].x.label
            for j, k in far
            for u, v in ((j, k), (k, j))
            if i == u and v in exterior
        }
        for i in added
    }
    require(
        deletes == {i: {j} for i, j in zip(added, DELETIONS, strict=True)},
        "wrong actual deletions",
    )
    for wing in (-1, 1):
        before = colour(data, active, wing, free=False)
        side = tuple(i for i in added if data[i].parent.wing == wing)
        require(
            {e for e in far if before[e[0]] == before[e[1]]} == {side}
            and all(
                any(
                    u == i
                    and before[v] == data[i].x.label
                    and data[v].parent.kind == "gate"
                    for p, q in far
                    for u, v in ((p, q), (q, p))
                )
                for i in side
            ),
            "wrong fixed-wing conflict",
        )
        after = colour(data, active, wing, free=True)
        require(proper(far, after), "free active repair fails")
        require(
            all(after[i] == data[i].x.label for i in exterior)
            and all(after[i] == i for i in BASE)
            and all(
                (after[i] == data[j].x.label) == (after[j] == data[i].x.label)
                for i, j in far
                if i in exterior and j in exterior
            ),
            "not an anchored empty-batch repair",
        )
    for i in added:
        wing = data[i].parent.wing
        sub = {e for e in far if i not in e}
        require(
            proper(sub, colour(data, activity(data, sub), wing, free=False)),
            "fixed rule still fails after deletion",
        )
    ordinary = {i: z.x.label for i, z in enumerate(data)}
    for i, z in enumerate(data):
        if z.parent.kind == "gate":
            ordinary[i] = 4 if z.parent.wing > 0 else 5
        elif z.parent.kind == "layer":
            ordinary[i] = min(z.parent.group)
    require(proper(far, ordinary), "unrestricted eight-colouring fails")
    print(
        f"{COUNT} sites, {len(far)} far edges; both fixed-wing recipes fail, "
        "both free-active repairs pass; unrestricted eight-colouring passes",
    )


def main() -> None:
    """Verify the proof constants and the scope counterexample."""
    require(argv[1:] in ([], ["--mutate"]), "unknown argument")
    check_cap()
    data = fixture(mutate=bool(argv[1:]))
    check_scope(data, graph(data))


if __name__ == "__main__":
    main()
