"""Eight exact outside additions: four monochromatic gate/layer pairs still need free labels."""

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv

from chain_check import (
    BASE,
    GAP,
    T2,
    Box,
    I,
    Pair,
    add,
    anchor,
    d2,
    fixture,
    label,
    rational,
    require,
    scale,
    sub,
    support,
)

RHO = Q(1, 10**9)
PARENTS = (8, 9, 13, 15, 18, 19, 23, 25)
HUES = (4, 4, 6, 6, 4, 4, 6, 6)


def close_move(p: Box, i: int, hue: int, *, mutate: bool) -> Box:
    """Strict ray followed by a normal push for layers, or a gate tangent and height push."""
    sign = 1 if p[8].lo > 0 else -1
    if i in (8, 13, 18, 23):
        low = set(BASE) - support(p)
        outward = -1 if mutate and i == 8 else 1
        d = rational((*(Q(j in low) - Q(1, 4) + (Q(j == hue) - Q(1, 8)) / 100 for j in BASE),
                      Q(sign * outward, 100)))
    else:
        d = add(sub(anchor(hue), p), rational((Q(0),) * 8 + (Q(-sign),)))
    return add(p, scale(d, I.p(RHO)))


def frozen_deletions(pts: list[Box], initial: list[int], units: set[Pair]) -> tuple[tuple[int, ...], ...]:
    """Actual deletions on the finite sample of all strict rays at parameter RHO."""
    roles = [(i, c) for i in range(28) for c in sorted(support(pts[i]))]
    roles.extend((i, initial[i]) for i in range(28, 60))
    start = len(roles)
    roles.extend(zip(PARENTS, HUES, strict=True))
    edges = [(i, j) for i, j in combinations(range(len(roles)), 2)
             if tuple(sorted((roles[i][0], roles[j][0]))) in units]
    active = {k for i, j in edges if roles[i][1] == roles[j][1] for k in (i, j)}
    require(set(range(start, len(roles))) <= active, "short sample misses actual activity")
    return tuple(tuple(sorted({roles[i][1] for i, j in edges if j == k and i not in active}))
                 for k in range(start, len(roles)))


def main() -> None:
    """Recompute compatibility, the outside tests, and actual structural obstructions."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    pts, initial, units, _ = fixture(mutate=False)
    extra = [close_move(pts[i], i, hue, mutate=bool(argv[1:])) for i, hue in zip(PARENTS, HUES, strict=True)]
    added_edges: set[Pair] = set()
    core_edges: set[Pair] = set()
    for k, (y, i, hue) in enumerate(zip(extra, PARENTS, HUES, strict=True)):
        p = pts[i]
        require(label(y) == hue and d2(y, p).hi < 4 * RHO**2, "incorrect strict ray")
        if i in (8, 13, 18, 23):
            require(y[8].lo > max(z[8].hi for z in pts[:28]) or y[8].hi < min(z[8].lo for z in pts[:28]),
                    "gate extra not beyond retained hull height")
        else:
            mask = support(p)
            require(sum(p[j].lo for j in mask) == Q(3, 2)
                    and all(sum(z[j].hi for j in mask) <= 1 for q, z in enumerate(pts[:28]) if q != i),
                    "layer support exposedness failed")
        for q, v in enumerate(pts):
            dist = d2(y, v)
            far = tuple(sorted((i, q))) in units
            require(0 < dist.lo <= dist.hi < 1 and (dist.lo > T2 if far else dist.hi < GAP), "extra-core classification failed")
            if far:
                require(dist.lo > T2 + 2 * RHO and dist.hi < 1 - RHO / 10, "no strict ray or transfer margin")
                core_edges.add((k, q))
        for earlier, z in enumerate(extra[:k]):
            dist = d2(y, z)
            far = tuple(sorted((i, PARENTS[earlier]))) in units
            require(0 < dist.lo <= dist.hi < 1 and (dist.lo > T2 if far else dist.hi < GAP), "extra-extra classification failed")
            if far:
                added_edges.add((earlier, k))
    require(all((i, i+1) in added_edges and HUES[i] == HUES[i+1] for i in range(0, 8, 2)), "missing monochromatic pair")
    require(not any(all(row[i] != row[j] for i, j in added_edges) for row in product(*((c, 8) for c in HUES))),
            "unexpected own-or-reserve colouring")
    for k in range(8):
        require(any(all(k in (i, j) or row[i] != row[j] for i, j in added_edges) for row in product(*((c, 8) for c in HUES))),
                "restricted extra obstruction is not deletion-minimal")
    paint = list(BASE) + [0] * 20
    for g, g_hue, low in ((8, 4, 0), (13, 4, 2), (18, 7, 0), (23, 7, 1)):
        paint[g] = g_hue
        for i in range(g+1, g+5):
            paint[i] = low
    paint[20] = 6
    require(all(paint[i] in support(p) for i, p in enumerate(pts[:28])), "nonmaximal old colour")
    core = paint + [8, 1, 0, 2] + initial[32:]
    require(all(core[i] != core[j] for i, j in units), "unverified old comparator")
    row = tuple(paint[i] for i in PARENTS)
    require(all(row[i] != row[j] for i, j in added_edges) and all(row[i] != core[j] for i, j in core_edges),
            "extra repair collision")
    require(all(not all(e in added_edges for e in combinations(s, 2)) for s in combinations(range(8), 4)),
            "unexpected K4")
    deletes = frozen_deletions(pts, initial, units)
    require(all(own not in bad and new not in bad for own, new, bad in zip(HUES, row, deletes, strict=True)),
            "short-guard frozen deletions spoil a claimed option")
    print(f"Eight extras outside K, {len(added_edges)} far edges, own-or-reserve impossible; free labels repair")
    print(f"Actual frozen deletions on the short-guard sample: {deletes}")


if __name__ == "__main__":
    main()
