"""Exact angular event sweep and signed reachability for owner-fan loans."""

# ruff: noqa: INP001
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import cmp_to_key
from itertools import combinations, product

from fans import Direction, Edge, Pattern, Point, require

OWNERS = range(3)
NUM_SECTORS = 6


def _phase60(a: int, b: int) -> tuple[int, Direction]:
    for k in range(NUM_SECTORS):
        if a > b >= 0:
            return k, (a, b)
        a, b = b, b - a  # turn -60 degrees
    msg = "zero patch bearing"
    raise ValueError(msg)


def _det(a: Direction, b: Direction) -> int:
    return a[0] * b[1] - a[1] * b[0]


def bits(mask: int) -> Iterator[int]:
    """Iterate chosen indices."""
    while mask:
        flag = mask & -mask
        yield flag.bit_length() - 1
        mask ^= flag


def sectors(points: Sequence[Point], indices: tuple[int, ...]) -> Iterator[Pattern]:
    """Enumerate all half-open 60° partitions modulo cyclic relabelling."""
    reading = {i: _phase60(*points[i][2:]) for i in indices}

    def compare(i: int, j: int) -> int:
        return -_det(reading[i][1], reading[j][1])

    events = sorted(indices, key=cmp_to_key(compare))
    masks = [0] * NUM_SECTORS
    for i in indices:
        masks[reading[i][0]] |= 1 << i
    yield tuple(masks)
    for rank, i in enumerate(events):
        k = reading[i][0]
        masks[k] ^= 1 << i
        masks[(k - 1) % NUM_SECTORS] |= 1 << i
        if rank + 1 < len(events) and compare(i, events[rank + 1]) != 0:
            yield tuple(masks)
    # All events crossed is exactly a cyclic shift of the first partition.


def neighbours(edges: set[Edge], n: int) -> Pattern:
    """Build symmetric edge masks."""
    adj = [0] * n
    for i, j in edges:
        require(0 <= i < j < n, "edge scope")
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def _touches(x: int, y: int, adj: Pattern) -> bool:
    return any(adj[i] & y for i in bits(x))


@dataclass(frozen=True, order=True)
class Fan:
    """Masks for the two reserves, inactive contacts and active loans."""

    r3: int
    r4: int
    fixed: int
    active: int


def _fans(points: Sequence[Point], inds: tuple[int, ...], adj: Pattern) -> tuple[Fan, ...]:
    choices: set[Fan] = set()
    for p in sectors(points, inds):
        for k in range(NUM_SECTORS):
            a, b, c, d, e, f = (p[(k + t) % NUM_SECTORS] for t in range(NUM_SECTORS))
            if _touches(c | d, c | d, adj) or _touches(e | f, e | f, adj):
                continue
            ra = sum(1 << i for i in bits(a) if adj[i] & b)
            rb = sum(1 << i for i in bits(b) if adj[i] & a)
            require(not _touches(a, a, adj) and not _touches(b, b, adj), "contact half")
            for active, r3 in product((ra, rb), (c | d, e | f)):
                choices.add(Fan(r3, (c | d | e | f) ^ r3, (a | b) ^ active, active))
    return tuple(sorted(choices))


def _compatible(x: Fan, y: Fan, adj: Pattern) -> bool:
    return not (_touches(x.r3, y.r3, adj) or _touches(x.r4, y.r4, adj))


def loan_signs(
    fans: tuple[Fan, Fan, Fan], owners: Pattern, adj: Pattern,
    lists: Sequence[frozenset[int]],
) -> int | None:
    """Return plus mask, or None for empty domains or opposing pins."""
    active = fans[0].active | fans[1].active | fans[2].active
    plus, minus = 0, 0
    for i in bits(active):
        k = owners[i]
        p, m = (k + 1) % 3, (k - 1) % 3
        can_p = p in lists[i] and not fans[p].fixed & adj[i]
        can_m = m in lists[i] and not fans[m].fixed & adj[i]
        if not (can_p or can_m):
            return None
        if not can_p:
            minus |= 1 << i
        if not can_m:
            plus |= 1 << i
    todo = plus
    while todo:
        if plus & minus:
            return None
        flag = todo & -todo
        todo ^= flag
        i = flag.bit_length() - 1
        new = adj[i] & fans[(owners[i] - 1) % 3].active & ~plus
        todo |= new
        plus |= new
    return plus


def search(
    points: Sequence[Point], owners: Pattern, edges: set[Edge],
    lists: Sequence[frozenset[int]], *, reserves_only: bool = False,
) -> tuple[Pattern | None, tuple[int, ...], int]:
    """Find an exact solution or exhaust all compatible reserve patterns."""
    n = len(points)
    require(len(owners) == len(lists) == n and all(o in OWNERS for o in owners), "scope")
    adj = neighbours(edges, n)
    options = tuple(_fans(points, tuple(i for i in range(n) if owners[i] == k), adj)
                    for k in OWNERS)
    choices = tuple(len(f) for f in options)
    n_compatible = 0
    cp12 = tuple(sum(1 << k for k, z in enumerate(options[2]) if _compatible(y, z, adj))
                 for y in options[1])
    for x in options[0]:
        cp02 = sum(1 << k for k, z in enumerate(options[2]) if _compatible(x, z, adj))
        for j, y in enumerate(options[1]):
            both = cp02 & cp12[j]
            if both == 0 or not _compatible(x, y, adj):
                continue
            for k in bits(both):
                f = x, y, options[2][k]
                n_compatible += 1
                plus = 0 if reserves_only else loan_signs(f, owners, adj, lists)
                if plus is None:
                    continue
                color = list(owners)
                for g in f:
                    for i in bits(g.r3):
                        color[i] = 3
                    for i in bits(g.r4):
                        color[i] = 4
                    for i in bits(g.active):
                        color[i] = (owners[i] + (1 if plus & (1 << i) else -1)) % 3
                if not reserves_only:
                    require(all(color[i] in lists[i] for i in range(n)), "actual list")
                    require(all(color[i] != color[j] for i, j in edges), "patch colouring")
                return tuple(color), choices, n_compatible
    return None, choices, n_compatible


def common(points: Sequence[Point], adj: Pattern) -> bool:
    """Check whether one labelled fan common to all owners has both reserves free."""
    for p in sectors(points, tuple(range(len(points)))):
        for offs in (0, 1):
            masks = tuple(p[(offs + k) % NUM_SECTORS] | p[(offs + k + 1) % NUM_SECTORS]
                          for k in (0, 2, 4))
            if any(not (_touches(x, x, adj) or _touches(y, y, adj))
                   for x, y in combinations(masks, 2)):
                return True
    return False
