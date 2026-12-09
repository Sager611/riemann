"""Exact packed-half enumeration at r=1/3; all bearings via determinants."""
# ruff: noqa: INP001
from collections import Counter
from collections.abc import Iterator, Sequence
from functools import cmp_to_key
from itertools import combinations, pairwise
from math import gcd
from sys import stdout

from fans import Direction, Edge, Pattern, Point, geometry, graph, require
from loans import Fan, bits, common_axis, loan_signs, neighbours
from phase_pilot import FOUR, split, tube

type Triple = tuple[Fan, Fan, Fan]
type Interval = tuple[int, int, int]  # (open left, closed right, C start offset)
type Options = dict[Fan, tuple[int, list[Interval]]]
COLOURS = range(3)
RAW_SIZE = 132
BLOCKER_SIZE = 98
PACKED_COUNT = 9488
PIN_FOUR: tuple[Point, ...] = (
    FOUR[0], FOUR[1], (35_030_000, 35_000_000, -93_609_990, -93_640_000), FOUR[3],
)


def det(x: Direction, y: Direction) -> int:
    """Oriented area, in units of the basis parallelogram."""
    return x[0] * y[1] - x[1] * y[0]


def ray(a: int, b: int) -> Direction:
    """Positive primitive representative of a nonzero direction."""
    g = gcd(a, b)
    require(g > 0, "zero bearing")
    return a // g, b // g


def turn(e: Direction, k: int) -> Direction:
    """Turn by k * 60 degrees counterclockwise in the equilateral basis."""
    a, b = e
    for _ in range(k % 6):
        a, b = a - b, a
    return a, b


def cmp(x: Direction, y: Direction) -> int:
    """Exact ray order from the positive first basis vector."""
    a = x[1] < 0 or (x[1] == 0 and x[0] < 0)
    b = y[1] < 0 or (y[1] == 0 and y[0] < 0)
    return int(a) - int(b) if a != b else -det(x, y)


def wedge(x: Direction, lo: Direction, hi: Direction) -> bool:
    """Left closed, right open; the counterclockwise wedge is shorter than pi."""
    return det(lo, x) >= 0 > det(hi, x)


def circle(lo: int, hi: int, n: int) -> int:
    """Cyclic bit interval (lo,hi], with equal endpoints meaning one full turn."""
    if lo < hi:
        return (2 << hi) - (2 << lo)
    return ((1 << n) - (2 << lo)) | ((2 << hi) - 1)


def fixture() -> tuple[Point, ...]:
    """Regenerate the reviewed shared-axis deletion-minimal witness."""
    patch, ext = split(tube(20, 2))
    require(len(patch) == RAW_SIZE and not ext, "tube fixture")
    owners, _ = geometry(patch)
    edges = graph(patch)

    def compatible(ids: list[int]) -> bool:
        points = tuple(patch[i] for i in ids)
        own = tuple(owners[i] for i in ids)
        adj = neighbours({(i, j) for i, j in combinations(range(len(ids)), 2)
                          if (ids[i], ids[j]) in edges}, len(ids))
        return common_axis(points, own, adj)

    kept = list(range(len(patch)))
    require(not compatible(kept), "initial shared-axis obstruction")
    for i in range(len(patch)):
        trial = [j for j in kept if j != i]
        if not compatible(trial):
            kept = trial
    require(len(kept) == BLOCKER_SIZE and not compatible(kept), "shared-axis reduction")
    require(compatible(kept[1:]), "first-point deletion control")
    return tuple(patch[i] for i in kept)


def touches(x: int, y: int, adj: Pattern) -> bool:
    """Whether a far pair joins these masks (which may overlap)."""
    return any(adj[i] & y for i in bits(x))


def halffans(
    points: Sequence[Point], ids: tuple[int, ...], adj: Pattern,
    e: Direction, k: int,
) -> Iterator[Fan]:
    """Test both reserve orders with selected endpoint e and offset k=0 or 4."""
    a, b, c, f = (turn(e, k + j) for j in (0, 1, 2, 4))
    lo, hi, r3, r4 = (sum(1 << i for i in ids if wedge(points[i][2:], low, up))
                      for low, up in ((a, b), (b, c), (c, f), (f, a)))
    require(lo + hi + r3 + r4 == lo | hi | r3 | r4 == sum(1 << i for i in ids),
            "partition coverage")
    if touches(r3, r3, adj) or touches(r4, r4, adj):
        return
    require(not touches(lo, lo, adj) and not touches(hi, hi, adj), "same-half edge")
    here, there = (lo, hi) if k == 0 else (hi, lo)
    active = sum(1 << i for i in bits(here) if adj[i] & there)
    fixed = (lo | hi) ^ active
    yield Fan(r3, r4, fixed, active)
    yield Fan(r4, r3, fixed, active)


def options(
    points: Sequence[Point], owners: Pattern, adj: Pattern,
) -> tuple[tuple[Direction, ...], tuple[Options, Options, Options]]:
    """Enumerate owner masks, keeping all possible packing-window starts."""
    pts = tuple(tuple(i for i, j in enumerate(owners) if j == k) for k in COLOURS)
    events = tuple({turn(ray(*points[i][2:]), j) for i in ids for j in range(6)}
                   or {turn((1, 0), j) for j in range(6)} for ids in pts)
    dirs = tuple(sorted(set().union(*events), key=cmp_to_key(cmp)))
    rank = {e: i for i, e in enumerate(dirs)}
    res: tuple[Options, Options, Options] = ({}, {}, {})
    for ids, cuts, out in zip(pts, events, res, strict=True):
        local = sorted(cuts, key=rank.__getitem__)
        for low, up in pairwise([local[-1], *local]):
            lo, hi = rank[low], rank[up]
            admissible = circle(rank[turn(low, -2)], hi, len(dirs))
            for k in (0, 4):
                for fan in halffans(points, ids, adj, up, k):
                    mask, spans = out.get(fan, (0, []))
                    spans.append((lo, hi, k))
                    out[fan] = mask | admissible, spans
    return dirs, res


def triangles(data: tuple[Options, Options, Options], adj: Pattern) -> Iterator[Triple]:
    """Exactly the mutually reserve-compatible triples of distinct masks."""
    def ok(x: Fan, y: Fan) -> bool:
        return not (touches(x.r3, y.r3, adj) or touches(x.r4, y.r4, adj))

    aa, bb, cc = (tuple(d) for d in data)
    bc = {b: sum(1 << j for j, c in enumerate(cc) if ok(b, c)) for b in bb}
    for a in aa:
        ac = sum(1 << j for j, c in enumerate(cc) if ok(a, c))
        for b in bb:
            shared = ac & bc[b]
            if shared and ok(a, b):
                for i in bits(shared):
                    yield a, b, cc[i]


def prune(
    fs: Triple, owners: Pattern, adj: Pattern, lists: Sequence[frozenset[int]],
) -> tuple[int, int, int]:
    """Return empty-domain, plus-pin and minus-pin masks."""
    empty = plus = minus = 0
    for i in bits(fs[0].active | fs[1].active | fs[2].active):
        k = owners[i]
        p, m = (k + 1) % 3, (k - 1) % 3
        has_p = p in lists[i] and not adj[i] & fs[p].fixed
        has_m = m in lists[i] and not adj[i] & fs[m].fixed
        if not (has_p or has_m):
            empty |= 1 << i
        elif not has_m:
            plus |= 1 << i
        elif not has_p:
            minus |= 1 << i
    return empty, plus, minus


def arrow(mask: int, fs: Triple, owners: Pattern, adj: Pattern) -> int:
    """All directed successors of mask."""
    out = 0
    for x in bits(mask):
        out |= adj[x] & fs[(owners[x] - 1) % 3].active
    return out


def colours(fs: Triple, owners: Pattern, pos: int) -> Pattern:
    """Build proper candidates from positive active signs and fixed masks."""
    cs = list(owners)
    for f in fs:
        for i in bits(f.r3):
            cs[i] = 3
        for i in bits(f.r4):
            cs[i] = 4
        for i in bits(f.active):
            cs[i] = (owners[i] + (1 if pos & (1 << i) else -1)) % 3
    return tuple(cs)


def _pick_end(
    dirs: tuple[Direction, ...], lo: int, hi: int, t: int,
) -> Direction | None:
    end = turn(dirs[t], 2)
    rank = dirs.index(end)
    inside = circle(lo, hi, len(dirs))
    if inside & (1 << t):
        return dirs[t]
    if inside & (1 << rank):
        return end
    if circle(t, rank, len(dirs)) & (1 << hi):
        return dirs[hi]
    return None


def witness(
    dirs: tuple[Direction, ...], opts: tuple[Options, Options, Options],
    fs: Triple, packed: int,
) -> tuple[Direction, tuple[tuple[Direction, int], ...]]:
    """Recover a packing window and each actual endpoint ray."""
    t = (packed & -packed).bit_length() - 1
    out = tuple(next((end, k) for lo, hi, k in opt[fan][1]
                     if (end := _pick_end(dirs, lo, hi, t)) is not None)
                for opt, fan in zip(opts, fs, strict=True))
    return dirs[t], out


def verify(points: tuple[Point, ...], edges: set[Edge]) -> Counter[str]:
    """Check the exact packed result and output counts over distinct owner masks."""
    owners, lists = geometry(points)
    adj = neighbours(edges, len(points))
    dirs, opts = options(points, owners, adj)
    count: Counter[str] = Counter()
    first = True
    for fs in triangles(opts, adj):
        count["compatible"] += 1
        packed = opts[0][fs[0]][0] & opts[1][fs[1]][0] & opts[2][fs[2]][0]
        if not packed:
            continue
        count["packed"] += 1
        if any(f.active for f in fs):
            count["nontrivial-actives"] += 1
        empty, p, m = prune(fs, owners, adj, lists)
        p1 = arrow(p, fs, owners, adj)
        p2 = arrow(p1, fs, owners, adj)
        require(not arrow(p2, fs, owners, adj), "packed path length")
        if empty:
            count["empty"] += 1
        elif p1 & m:
            count["path-1"] += 1
        elif p2 & m:
            count["path-2"] += 1
        else:
            count["pass"] += 1
            if first:
                first = False
                cs = colours(fs, owners, p | p1 | p2)
                require(all(c in li for c, li in zip(cs, lists, strict=True)),
                        "actual list")
                require(all(cs[i] != cs[j] for i, j in edges), "proper colouring")
                t, ends = witness(dirs, opts, fs, packed)
                for j, ((e, k), f) in enumerate(zip(ends, fs, strict=True)):
                    ix = tuple(i for i, o in enumerate(owners) if o == j)
                    require(f in halffans(points, ix, adj, e, k), "witness fan")
                stdout.write(f"example window-start={t}; (endpoint,offset)={ends}; "
                             f"reserve-3 sizes={[f.r3.bit_count() for f in fs]}; "
                             f"active={[f.active.bit_count() for f in fs]}\n")
    stdout.write(f"{len(points)} patch, {len(edges)} far, {len(dirs)} window events, "
                 f"patterns={tuple(map(len, opts))}, {dict(count)}; "
                 f"actual deletions={dict(Counter(5-len(li) for li in lists))}\n")
    return count


def _pin_control() -> None:
    u = ray(*PIN_FOUR[2][2:])
    cuts = (turn(u, 2), turn(u, 4), turn(u, 2))

    def fixed(points: tuple[Point, ...], *, flipped: bool = False) -> int | None:
        own, li = geometry(points)
        edges = graph(points)
        adj = neighbours(edges, len(points))
        offsets = (0, 4, 4) if flipped else (4, 0, 0)
        ends = (u, u, u) if flipped else cuts
        f0, f1, f2 = (next(halffans(points, tuple(i for i, j in enumerate(own)
                                               if j == k), adj, e, shift))
                      for k, (e, shift) in enumerate(zip(ends, offsets, strict=True)))
        fs = f0, f1, f2
        if points == PIN_FOUR and not flipped:
            require((f0, f1) == (Fan(0, 0, 4, 1), Fan(0, 0, 8, 2)), "pin halves")
            require(prune(fs, own, adj, li) == (0, 2, 1), "packed pin control")
            require(arrow(2, fs, own, adj) == 1, "opposed pins")
        signs = loan_signs(fs, own, adj, li)
        if signs is not None:
            cs = colours(fs, own, signs)
            require(all(cs[i] != cs[j] for i, j in edges), "pin control proper")
            require(all(c in a for c, a in zip(cs, li, strict=True)),
                    "pin control list")
        return signs

    own, li = geometry(PIN_FOUR)
    require(own == (0, 1, 0, 1) and all(a == set(range(5)) for a in li), "pin lists")
    require(graph(PIN_FOUR) == {(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)},
            "pin graph")
    require(fixed(PIN_FOUR) is None, "packed opposing pins")
    require(fixed(PIN_FOUR, flipped=True) is not None, "flip both halves")
    for i in range(len(PIN_FOUR)):
        require(fixed(PIN_FOUR[:i] + PIN_FOUR[i + 1:]) is not None, "pin deletion")
    require(verify(PIN_FOUR, graph(PIN_FOUR))["path-1"] > 0, "packing replay")


def _main() -> None:
    _pin_control()
    points = fixture()
    count = verify(points, graph(points))
    require(count["compatible"] == count["packed"] == count["pass"] == PACKED_COUNT,
            "packed witness counts")
    _, ls = geometry(points)
    deleted = [[i for i, li in enumerate(ls) if c not in li] for c in COLOURS]
    stdout.write(f"fixture deletions by colour: {deleted}\n")


if __name__ == "__main__":
    _main()
