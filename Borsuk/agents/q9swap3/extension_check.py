"""Verify the guarded wing menu and actual common-pair lists on out-of-tube inputs."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv

from chain_check import (
    BASE,
    LABELS,
    T2,
    TARGETS,
    Box,
    I,
    Pair,
    add,
    anchor,
    fixture,
    require,
    scale,
    support,
)
from hull_check import RADIUS
from orbit_check import (
    COLOURS,
    D2_DEN,
    N_OLD,
    NEUTRAL,
    PERMS,
    Pool,
    Vertex,
    d2,
    domain,
    grid,
    solve,
)
from port_geometry import ROWS, additions, nearest

GATES = (8, 13, 18, 23)
HUE_BLOCKS = (frozenset(range(4)), frozenset(range(4, 8)))
START = 28
CORE = 60


@dataclass(frozen=True)
class Sample:
    """All actual far edges and activity of one finite retained-ray input."""

    pool: Pool
    active: frozenset[int]
    edges: set[Pair]
    blockers: dict[Pair, int]
    added: tuple[int, ...]


def mix(x: Box, y: Box, t: Q) -> Box:
    """Exact barycentric interpolation."""
    return add(scale(x, I.p(1 - t)), scale(y, I.p(t)))


def old_menu(maxima: list[frozenset[int]], h: frozenset[int]) -> list[int] | None:
    """All guarded options can avoid the kept hues using a wing-gate pattern."""
    for gs in product(*(sorted(maxima[g] - h) for g in GATES)):
        if set(gs[:2]) & set(gs[2:]):
            continue
        row = list(BASE)
        for k, hue in zip(GATES, gs, strict=True):
            row.append(hue)
            for j in range(k + 1, k + 5):
                avail = maxima[j] - h - {hue}
                if not avail:
                    break
                row.append(min(avail))
        if len(row) == N_OLD:
            return row
    return None


def borrow(maxima: list[frozenset[int]], h: frozenset[int]) -> tuple[Pair, ...]:
    """Ordered borrowed hues outside each target's maxima and the kept hues."""
    return tuple((a, b) for a, b in product(sorted(set(BASE) - maxima[9] - h),
                                             sorted(set(BASE) - maxima[20] - h)) if a != b)


def check_midpoint(pts: list[Box], *, mutate: bool) -> None:
    """The two old reserve candidates have a common midpoint inside the anchors."""
    m = mix(pts[28], pts[29 if mutate else 30], Q(1, 2))
    require(m[8].lo <= 0 <= m[8].hi and all(p.lo > 0 for p in m[:8]), "midpoint not in the anchor simplex")
    cap = I.p(Q(3, 4)) + sum((p.square() for p in m[:8]), I.p(0)) * I.p(Q(1, 2))
    require(cap.hi < Q(17, 20), "midpoint cap failed")
    print("Midpoint cap: min(d²(y,x₀),d²(y,x₂)) < 17/20")


def check_menu(maxima: list[frozenset[int]], far: set[Pair], blockers: dict[Pair, int]) -> None:
    """Exhaust the old guarded palette and borrowed hues for every kept-hue mask."""
    good: set[frozenset[int]] = set()
    for mask in range(256):
        h = frozenset(j for j in BASE if mask & (1 << j))
        row = old_menu(maxima, h)
        if row is not None and borrow(maxima, h):
            require(all(row[i] in maxima[i] - h for i in range(8, N_OLD)), "unguarded hue in menu")
            require(all(row[i] != row[j] for i, j in far if j < N_OLD), "old active edge collision")
            good.add(h)
        else:
            require(len(h) > 3 and h not in HUE_BLOCKS, "basic guarded hue mask fails")
    require(LABELS == (0, 1, 0, 2) and 3 not in maxima[9] and 4 not in maxima[20], "bad one-point borrow")
    new_edges = (set(zip(TARGETS, range(START, START + 4), strict=True))
                 | set(product(range(START, START + 2), range(START + 2, START + 4)))
                 | {(START + j, i) for (j, _), i in blockers.items()})
    require({(i, j) for i, j in far if j >= N_OLD} == new_edges, "unexpected core edge")
    print(f"Guarded palette supports {len(good)}/256 hue masks, including all ≤3 and both four-hue blocks")


def example(which: str) -> tuple[Sample, list[frozenset[int]]]:
    """Build exact out-of-tube additions and the inherited short guards."""
    pts, initial, units, blockers = fixture(mutate=False)
    maxima = [support(p) for p in pts[:N_OLD]]
    origin = (*(I.p(Q(1, 8)) for _ in BASE), I.p(0))
    tubes = [grid(mix(tuple(p[k] for k in (*lo, *hi, 8)), origin, Q(1, 10**9)))
             for lo, hi in product(PERMS, NEUTRAL) for p in pts[START : START + 4]]
    if which == "pin":
        pin_i = next(i for i, row in enumerate(ROWS) if row[:3] == (9, 1, 0))
        ys = (additions(pts)[2 * pin_i],)
        units |= {(0, CORE), (9, CORE)}  # proven by subtracting the two sphere equations
    elif which == "cross":
        ys = (mix(pts[28], pts[29], Q(1, 10**8)), mix(pts[30], pts[31], Q(1, 10**8)))
    else:
        ys = (mix(pts[28], pts[29], Q(1, 10**8)),)
    require(all(d2(grid(y), g)[0] > D2_DEN * RADIUS**2 for y, g in product(ys, tubes)), "addition inside a certified tube")
    added = tuple(range(CORE, CORE + len(ys)))
    pts.extend(ys)
    initial.extend(nearest(y) for y in ys)
    vertices = [Vertex(grid(p), c, i if i < N_OLD else -1) for i, (p, c) in enumerate(zip(pts, initial, strict=True))]
    for i in range(8, N_OLD if which != "bare" else 8):
        for h in sorted(maxima[i]):
            ray: Box = mix(pts[i], anchor(h), Q(1, 10**9))
            require(nearest(ray) == h, "unstable strict old ray label")
            vertices.append(Vertex(grid(ray), h, i))
    full = (1 << len(vertices)) - 1
    data = Pool(vertices, [full] * len(vertices), [0] * len(vertices), [0] * len(vertices))
    edges: set[Pair] = set()
    active: set[int] = set()
    for (i, x), (j, y) in combinations(enumerate(vertices), 2):
        lo, hi = d2(x.box, y.box)
        require(lo > 0, "duplicate on probe")
        if (i, j) in units:
            require(lo <= D2_DEN <= hi, "known unit not enclosed")
        else:
            require(hi <= D2_DEN, f"unchecked probe compatibility: {i},{j}")
        if lo > D2_DEN * T2:
            edges.add((i, j))
            if x.initial == y.initial:
                active.update((i, j))
        else:
            require(hi <= D2_DEN * T2, "ambiguous probe edge")
    require(set(added) <= active, "probe is not active")
    require(len(added) == 1 or added in edges, "two-addition probe not mutually far")
    return Sample(data, frozenset(active), edges, blockers, added), maxima


def verify(s: Sample, p: tuple[int, ...], colour: list[int]) -> dict[int, tuple[int, ...]]:
    """Check actual exterior labels, active lists, and all active-active edges."""
    require(len(colour) == len(s.pool.vertices), "colour row length")
    for i, c in enumerate(colour):
        require(c in domain(s.pool, 2 * i + (i in s.active), p), "illegal exterior move or anchor")
    deletes: dict[int, set[int]] = {i: set() for i in s.active}
    for i, j in s.edges:
        if i in s.active and j not in s.active:
            deletes[i].add(colour[j])
        elif j in s.active and i not in s.active:
            deletes[j].add(colour[i])
        else:
            require(colour[i] != colour[j], "same-role far collision")
    lists = {i: tuple(c for c in COLOURS if c not in bad) for i, bad in deletes.items()}
    require(all(colour[i] in opts for i, opts in lists.items()), "actual frozen deletion blocks claimed borrow")
    return lists


def assign_old(s: Sample, row: list[int], c: list[int]) -> None:
    """Copy the actual colour of each active old endpoint's representative."""
    for i in sorted(s.active):
        k = s.pool.vertices[i].parent
        if k >= 0 and k in s.active:
            c[i] = row[k]
        elif k >= 0:
            c[i] = c[k]


def neutral(s: Sample) -> int:
    """On a guarded one-point input, choose the neutral repair avoiding its far edges."""
    c = [p.initial for p in s.pool.vertices]
    (y,) = s.added
    require(y in s.active, "neutral test lacks an active extra")
    require((28, y) not in s.edges or (30, y) not in s.edges, "both reserve candidates are far")
    r = 28 if (28, y) not in s.edges else 30
    row = c[:N_OLD]
    for i in GATES:
        row[i] = (4 if i < 18 else 7) if r == 28 else (5 if i < 18 else 6)
    row[20 if r == 28 else 9] = 6 if r == 28 else 4
    assign_old(s, row, c)
    c[r] = c[y] = 8
    verify(s, (), c)
    print(f"  neutral loan verified without swaps; core reserve at x{r - START}")
    return r


def table(s: Sample, maxima: list[frozenset[int]], mutate: bool) -> tuple[Pair, list[int]]:
    """Use reserve at the first extra, own at the second, and borrow by wing."""
    c = [p.initial for p in s.pool.vertices]
    h = frozenset(c[i] for i in s.added[1:])
    row = old_menu(maxima, h)
    require(row is not None, "missing guarded palette")
    if row is not None:
        assign_old(s, row, c)
    a, b = borrow(maxima, h)[0]
    for j in range(4):
        hue, other = (a, b) if j < 2 else (b, a)
        require(START + j in s.active, "core lost a full guard")
        c[START + j] = hue
        for k in BASE:
            if k == LABELS[j]:
                continue
            i = s.blockers[j, k]
            if k == hue or i in s.active and k in h:
                c[i] = other
    c[s.added[0]] = 8
    if mutate:
        i = s.blockers[0, a]
        require(i not in s.active, "mutant does not hit a frozen deletion")
        c[i] = a
    return (min(a, b), max(a, b)), c


def no_guards(s: Sample) -> tuple[Pair, list[int]]:
    """Put reserve on the added point's side and use the two private base loans."""
    c = [p.initial for p in s.pool.vertices]
    (y,) = s.added
    wing = s.pool.vertices[y].box[8][0] >= 0
    for i in GATES:
        if i in s.active and (s.pool.vertices[i].box[8][0] >= 0) == wing:
            c[i] = 8
    c[28], c[30], c[y] = 3, 4, 8
    c[s.blockers[0, 3]], c[s.blockers[2, 4]] = 4, 3
    return (3, 4), c


def all_pairs(s: Sample) -> None:
    """Enumerate common-pair feasibility on the same exact guarded input."""
    roles = [2 * i + (i in s.active) for i in range(len(s.pool.vertices))]
    for i in sorted(s.active):
        parent = s.pool.vertices[i].parent
        if parent >= 0:
            roles[i] = roles[parent]
    edges = {(min(roles[i], roles[j]), max(roles[i], roles[j])) for i, j in s.edges}
    require(all(i != j for i, j in edges), "projection collapsed a far edge")
    total = 0
    for p in ((), *combinations(COLOURS, 2)):
        row = solve(s.pool, edges, p)
        require(row is not None, f"no replayed colouring for pair {p}")
        if row is not None:
            verify(s, p, [row[r] for r in roles])
            total += 1
    print(f"  {total}/37 quotient options witnessed with actual lists (including no change)")


def main() -> None:
    """Verify menus and exact test inputs or reject a wrong blocker colour."""
    require(argv[1:] in ([], ["--mutate"], ["--mutate-cut"], ["--pairs"]), "unknown arguments")
    pts, _, edges, blockers = fixture(mutate=False)
    check_midpoint(pts, mutate=argv[1:] == ["--mutate-cut"])
    check_menu([support(p) for p in pts[:N_OLD]], edges, blockers)
    for which in ("pin", "cross", "bare"):
        s, maxima = example(which)
        p, cols = no_guards(s) if which == "bare" else table(s, maxima, argv[1:] == ["--mutate"])
        lists = verify(s, p, cols)
        print(f"{which}: {len(s.active)} active, {len(s.edges)} edges, pair {p}, added lists {[lists[i] for i in s.added]}")
        if which == "pin":
            require(neutral(s) == 28, "expected first neutral profile")
        elif which == "cross":
            omit, y = s.added
            kept = {e for e in s.edges if omit not in e}
            active = frozenset(i for a, b in kept if s.pool.vertices[a].initial == s.pool.vertices[b].initial
                               for i in (a, b))
            require(neutral(Sample(s.pool, active, kept, s.blockers, (y,))) == 30, "expected second neutral profile")
        if argv[1:] == ["--pairs"]:
            all_pairs(s)


if __name__ == "__main__":
    main()
