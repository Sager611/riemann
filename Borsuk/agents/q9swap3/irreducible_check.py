"""Resolve the detached eight-vertex reserve obstruction against arbitrary frozen extras."""

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv

from chain_check import T2, Box, d2, fixture, require
from irreducible_eight import EDGES, HUES, leaves, points
from neutral_trap_geometry import traps
from trap_colour_check import R as TRAP_R
from trap_colour_check import safe

R = Q(1, 10**9)
W3 = ((1, 5686), (6, 5169), (7, 1888), (29, 85049), (45, 2208))
F3 = ((0, 399), (2, 8213), (4, 1584), (5, 2295))
W2 = ((3, 788), (4, 4564), (14, 89269), (36, 5527))
F2 = ((0, 1223), (1, 159), (6, 2887), (7, 2549))


def tube(core: list[Box], y: Box, c: int) -> None:
    """Every compatible point in the tube keeps its strict hue and detachment."""
    require(all(y[c].lo - y[j].hi > 2 * R for j in range(8) if j != c), "tube loses strict hue")
    require(all(d2(y, p).hi + 3 * R < T2 for p in core), "tube joins the guarded core")


def main() -> None:
    """Certificate: one protected foreign colour suffices; a second profile also works."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    core, _, _, _ = fixture(mutate=False)
    ys = points(core)
    for y, c in zip(ys, HUES, strict=True):
        tube(core, y, c)
    for i, j in combinations(range(8), 2):
        d = d2(ys[i], ys[j])
        require(d.lo - 5 * R > T2 if (i, j) in EDGES else d.hi + 5 * R < T2, "tube misses its far/nonfar band")
    require(not any(all(c[i] != c[j] for i, j in EDGES) for c in product(*((h, 8) for h in HUES))),
            "own-or-reserve unexpectedly works")
    row_a = (8, 6, 8, 4, 4, 8, 6, 3) if not argv[1:] else (8, 6, 8, 4, 4, 8, 6, 6)
    row_b = (6, 8, 4, 2, 8, 4, 8, 6)
    require(all(row[i] != row[j] for row in (row_a, row_b) for i, j in EDGES), "missing foreign escape creates a collision")
    cap3 = safe(core, ys[7], W3, F3)
    cap2 = safe(core, ys[3], W2, F2, hue=2)
    require(max(cap3, cap2) + 3 * R < Q(999, 1000), "unprotected foreign escape")
    cross = max(d2(y, ys[7]).hi for y in traps(core))
    require(cross + 4 * (TRAP_R + R) < T2, "colour-3 tube not short to trap hull")
    print(f"Two protected colours on the detached tubes: {float(cap3):.8f}, {float(cap2):.8f}")
    print(f"Trap-hull cross bound to the colour-3 tube: {float(cross + 4 * (TRAP_R + R)):.8f}")

    zs = leaves(core, ys)
    require(0 < d2(*zs).hi < T2, "detached leaf pair is not compatible and short")
    menus = [(c, 8) for c in (*HUES, 4, 6)]
    menus[3] += (2,)
    menus[7] += (3,)
    masks = {frozenset(i for i, c in enumerate(x) if c == 8)
             for x in product(*menus[:8]) if all(x[i] != x[j] for i, j in EDGES)}
    require(masks == {frozenset({0, 2, 5}), frozenset({1, 4, 6})}, "unexpected reserve profiles")
    outer_edges = EDGES | {(1, 8), (2, 8), (5, 9), (6, 9)}
    require(not any(all(x[i] != x[j] for i, j in outer_edges) for x in product(*menus)),
            "protected-entry rule repaired both leaves")
    for k, (z, h, row) in enumerate(zip(zs, (4, 6), (row_a, row_b), strict=True), 8):
        tube(core, z, h)
        require(all(d2(y, z).hi + 5 * R < T2 for y, c in zip(ys, row, strict=True) if c == h),
                f"leaf {k} cannot retain its hue on the relevant profile")
    print("Two active leaves jointly defeat the restricted lists; either individual leaf tube lifts without swaps")


if __name__ == "__main__":
    main()
