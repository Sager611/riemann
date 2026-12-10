"""Actual-list common-pair replays for one-point attacks and neutral-trap packets."""

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

from chain_check import T2, Box, Pair, anchor, fixture, require, sites
from eight_extra_check import HUES, PARENTS, RHO, close_move
from extension_check import Sample, mix, verify
from irreducible_eight import leaves
from irreducible_eight import points as irreducible
from neutral_trap_geometry import traps
from orbit_check import COLOURS, D2_DEN, Pool, Vertex, d2, grid, solve
from port_geometry import ROWS, additions, nearest


def setup(which: str) -> Sample:
    """Retain all prototype colours as actual strict guard-ray representatives."""
    pts, initial, units, blockers = fixture(mutate=False)
    outer = [close_move(pts[i], i, j, mutate=False) for i, j in zip(PARENTS, HUES, strict=True)]
    extra: tuple[Box, ...]
    if which in ("pin", "five"):
        row = next(i for i, x in enumerate(ROWS) if x[:3] == (9, 1, 0))
        extra = (additions(pts)[2 * row],)
        units.update(((0, 68), (9, 68)))
        if which == "five":
            extra = (*extra, *traps(pts))
    elif which == "borrower":
        extra = (mix(pts[28], pts[29], Q(1, 10**8)),)
    elif which == "frozen":
        extra = (close_move(pts[21], 21, 2, mutate=False),)
    elif which in ("duo", "quartet"):
        z = traps(pts)
        extra = (z[0], z[2]) if which == "duo" else z
    elif which in ("irreducible", "leaf4", "leaf6", "both-leaves"):
        extra = irreducible(pts)
        if which != "irreducible":
            new = leaves(pts, extra)
            extra += {"leaf4": new[:1], "leaf6": new[1:], "both-leaves": new}[which]
    else:
        raise ValueError(f"unknown input {which}")
    pts.extend((*outer, *extra))
    initial.extend((*HUES, *(nearest(y) for y in extra)))
    added = tuple(range(60, len(pts)))
    for i, p in enumerate(sites()):
        maximum = max(z.lo for z in p[:8])
        for j in range(8):
            if i >= 8 and p[j].lo == maximum:
                ray = mix(p, anchor(j), RHO)
                require(nearest(ray) == j, "guard-ray label changed")
                pts.append(ray)
                initial.append(j)
    vertices = [Vertex(grid(x), c, -1) for x, c in zip(pts, initial, strict=True)]
    n = len(vertices)
    edges: set[Pair] = set()
    active: set[int] = set()
    for (i, x), (j, yv) in combinations(enumerate(vertices), 2):
        lo, hi = d2(x.box, yv.box)
        require(lo > 0, f"duplicate {i},{j}")
        if (i, j) in units:
            require(lo <= D2_DEN <= hi and lo > T2 * D2_DEN, "analytic unit not enclosed")
        else:
            require(hi <= D2_DEN, f"unverified compatibility {i},{j}")
        if lo > T2 * D2_DEN:
            edges.add((i, j))
            if x.initial == yv.initial:
                active.update((i, j))
        else:
            require(hi <= T2 * D2_DEN, f"ambiguous edge {i},{j}")
    require(set(added) & active == set(added) - ({68} if which == "frozen" else set()), "unexpected activity")
    if which in ("duo", "quartet", "five"):
        start = 9 if which == "five" else 8
        require(all((a, i) in edges for i in added[start:] for a in ((9, 30) if initial[i] < 6 else (20, 28))),
                "required profile trap contacts missing")
    if which in ("irreducible", "leaf4", "leaf6", "both-leaves"):
        detached = set(added[8:])
        require(all((i in detached) == (j in detached) for i, j in edges), "detached role has an external far edge")
    return Sample(Pool(vertices, [0] * n, [0] * n, [0] * n), frozenset(active), edges, blockers, added)


def all_actual_pairs(s: Sample, *, mutate: bool) -> None:
    """Search the full finite graph in each exterior pair, then verify actual lists."""
    roles = [2 * i + (i in s.active) for i in range(len(s.pool.vertices))]
    edges = {(roles[i], roles[j]) for i, j in s.edges}
    for pair in ((), *combinations(COLOURS, 2)):
        row = solve(s.pool, edges, pair)
        require(row is not None, f"missing positive row for pair {pair}")
        if row is None:
            raise ValueError("cannot verify absent row")
        c = [row[i] for i in roles]
        if mutate and not pair:
            c[61] = c[60]
        verify(s, pair, c)


def main() -> None:
    """Replay three distinct one-extra inputs or reject a single bad colour."""
    require(argv[1:] in ([], ["--mutate"], ["--traps"], ["--irreducible"], ["--leaves"]), "unknown arguments")
    cases = {"--traps": ("duo", "quartet", "five"), "--irreducible": ("irreducible",),
             "--leaves": ("leaf4", "leaf6", "both-leaves")}.get(
        argv[1] if argv[1:] else "", ("pin", "borrower", "frozen"))
    for which in cases:
        sample = setup(which)
        all_actual_pairs(sample, mutate=argv[1:] == ["--mutate"])
        print(f"{which}: {len(sample.edges)} actual edges, 37/37 options including no swaps")


if __name__ == "__main__":
    main()
