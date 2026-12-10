"""Disjoint full frozen singleton projections despite a no-swap joint repair."""

from fractions import Fraction as Q
from itertools import product
from sys import argv

from chain_check import (
    T2,
    B,
    Box,
    C,
    H,
    Pair,
    add,
    anchor,
    d2,
    far_edges,
    label,
    require,
    scale,
    sites,
    support,
)
from chain_check import I as Interval
from hull_choice_check import COLOURS, NEG, PAIRS, POS, components

INTERFACE = (NEG, POS, 9, 19)
NOLD = 38
HIGHS = {0, 3, 6, 7}
Projections = dict[bytes, int]  # unchanged old vertices -> bit set of interface tuples


def attachments(*, mutate: bool) -> tuple[Box, Box]:
    """Balanced mass on the two opposite gate low pairs; exact double contacts."""
    k = Q(3, 16) + C*C/2 - C/4
    numerator = Interval.p(Q(5, 16) - k - C/4) + H.square()
    denom = Interval.p(2*B) - H*Interval.p(2)

    def height(w: Interval) -> Interval:
        return (numerator + w)/denom

    def deficit(w: Q) -> Interval:
        t = height(Interval.p(w))
        return Interval.p(Q(1, 8) + w + 4*w*w + k + C/4 - 1) + t.square() + t*Interval.p(2*B)

    lo, hi = Q(1, 25), Q(2, 25)
    require(numerator.lo > 0 and deficit(lo).hi < 0 < deficit(hi).lo, "unbracketed double contact")
    for _ in range(42):
        m = (lo+hi)/2
        f = deficit(m)
        if f.hi < 0:
            lo = m
        else:
            require(f.lo > 0, "ambiguous double-contact bisection")
            hi = m
    w = Interval(lo, hi)
    r = Interval.p(Q(1, 10**9))
    tilt = Interval.p(Q(1, 10**5 if mutate else 10**11))
    mu = tuple((Interval.p(Q(1, 4))+w if i in HIGHS else -w) * (Interval.p(1)-r)
               + r*Interval.p(Q(1, 8)) + tilt*Interval.p((i == 0)-(i == 3)) for i in range(8))
    s = height(w) * (Interval.p(1)-r)
    return (*mu, -s), (*mu, s)


def fixture(*, mutate: bool) -> tuple[list[int], set[Pair]]:
    """All exact compatibilities, pins, strict labels and new far edges."""
    p = sites()
    e = far_edges(p, set())
    ports = (*product((NEG, POS), (4, 5, 6, 7)), (8, 3), (18, 3))
    r = Interval.p(Q(6, 10**8))
    rays = tuple(add(scale(p[i], Interval.p(1)-r), scale(anchor(j), r)) for i, j in ports)
    p.extend((*rays, *attachments(mutate=mutate)))
    initial = [min(support(x)) for x in p[:28]] + [label(x) for x in p[28:]]
    require(tuple(initial[28:]) == (*tuple(j for _, j in ports), 0, 0), "wrong strict labels")
    for i in range(28, len(p)):
        for j in range(i):
            d = d2(p[i], p[j])
            require(0 < d.lo <= d.hi < 1, f"new incompatibility {j},{i}")
            if d.lo > T2:
                e.add((j, i))
            else:
                require(d.hi < T2, f"ambiguous edge {j},{i}")
    require({i for i, j in e if j == NOLD} == {9, 14, 18, 23, 32, 33, 34, 35, 37}, "wrong negative attachment contacts")
    require({i for i, j in e if j == NOLD+1} == {8, 13, 19, 24, 28, 29, 30, 31, 36}, "wrong positive attachment contacts")
    return initial, e


def encode(row: tuple[int, ...]) -> int:
    """Rank the four interface entries."""
    return sum(c * 9**i for i, c in enumerate(row))


def projection(initial: list[int], edges: set[Pair], add_ids: tuple[int, ...], pair: tuple[int, ...]) -> Projections:
    """Exact full old-colour projection; each omitted exterior bit is actually varied."""
    vertices = set(range(NOLD)) | set(add_ids)
    e = {(i, j) for i, j in edges if {i, j} <= vertices}
    a = {v for i, j in e if initial[i] == initial[j] for v in (i, j)}
    require(a == {NEG, POS, *add_ids, *(9 if u == NOLD else 19 for u in add_ids)}, "wrong activity witnesses")
    f = vertices - a
    stable = sorted(set(range(NOLD)) - set(INTERFACE))
    ar = sorted(a)
    ids = {v: i for i, v in enumerate(ar)}
    adjacent = {v: set[int]() for v in vertices}
    for i, j in e:
        adjacent[i].add(j)
        adjacent[j].add(i)
    intern = [(ids[i], ids[j]) for i, j in e if {i, j} <= a]
    bits = components(f, e, initial, pair)
    out: Projections = {}
    cache: dict[tuple[tuple[frozenset[int], ...], tuple[int, ...]], int] = {}
    for flip in product((False, True), repeat=len(bits)):
        ext = initial.copy()
        for b, cc in zip(flip, bits, strict=True):
            if b:
                for v in cc:
                    ext[v] = pair[1] if ext[v] == pair[0] else pair[0]
        require(all(ext[i] != ext[j] for i, j in e if {i, j} <= f), "inconsistent exterior flip")
        lists = tuple(frozenset(COLOURS)-{ext[x] for x in adjacent[y] & f} for y in ar)
        if not pair:
            require(all(lists[ids[j]] == {0, 8} for j in (NEG, POS, *add_ids)), "not the asserted actual lists")
        signature = (lists, tuple(ext[v] for v in INTERFACE if v in f))
        if signature not in cache:
            mask = 0
            for colours in product(*lists):
                if all(colours[i] != colours[j] for i, j in intern):
                    stamp = encode(tuple(colours[ids[v]] if v in a else ext[v] for v in INTERFACE))
                    mask |= 1 << stamp
            cache[signature] = mask
        if mask := cache[signature]:
            key = bytes(ext[v] for v in stable)
            out[key] = out.get(key, 0) | mask
    return out


def main() -> None:
    """Check all four geometries and all common pairs, including full singleton overlap."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    initial, edges = fixture(mutate=bool(argv[1:]))
    cases = ((), (NOLD,), (NOLD+1,), (NOLD, NOLD+1))
    overlap = []
    for pair in PAIRS:
        base, one, two, joint = (projection(initial, edges, c, pair) for c in cases)
        require(all((base, one, two, joint)), "an unrestricted option failed")
        common = {key: bits & two.get(key, 0) for key, bits in one.items()}
        require(all(bits & ~joint.get(key, 0) == 0 for key, bits in common.items()), "a shared old row failed to glue")
        if any(common.values()):
            overlap.append(pair)
        if not pair:
            require(not any(common.values()), "frozen singleton projections overlap")
            key = next(iter(joint))
            require(bool(joint[key] & (1 << encode((0, 8, 1, 0)))), "expected third repair missing")
            counts = tuple(sum(v.bit_count() for v in z.values()) for z in (base, one, two, joint))
            require(counts == (2, 12, 12, 72), "wrong full frozen projections")
            print("Frozen case: full projection counts", counts)
    print(f"All 37 options for each input at 40 sites and {len(edges)} far edges")
    require(tuple(overlap) == PAIRS[1:], "unexpected common singleton pair options")
    print("All 36 nonempty pairs admit a common singleton old row; the empty batch does not")


if __name__ == "__main__":
    main()
