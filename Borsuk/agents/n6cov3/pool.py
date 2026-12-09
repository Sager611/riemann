#!/usr/bin/env python3
"""Exact outward screen for real loans in the inherited anchored pool."""

# /// script
# dependencies = ["numpy"]
# ///
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt
from sys import argv

type Box = tuple[F, F]
type Profile = tuple[Box, ...]
type Point = tuple[Profile, Profile, Box]
type Perm = tuple[int, ...]
type Key = tuple[int, Point]

N = 4
P = tuple(permutations(range(N)))
ID = P[0]
SCORE = (
    (1209, -403, -403, -403),
    (-403, 1193, -555, -235),
    (-403, -235, 1193, -555),
    (-403, -555, -235, 1193),
)
NAMES = ("M", "V", "x5", "y5", "z5", "x6", "y6")
WEAK = frozenset((1, 4))


def require(ok: bool, text: str) -> None:
    if not ok:
        raise ValueError(text)


def exact(x: F | int) -> Box:
    return F(x), F(x)


def comp(x: Box) -> Box:
    return 1 - x[1], 1 - x[0]


def root(x: F) -> Box:
    d = 10**12
    m = isqrt(x.numerator * d**2 // x.denominator)
    lo, hi = F(m, d), F(m + 1, d)
    require(lo**2 <= x < hi**2, "root bracket")
    return lo, hi


def weight(x: F) -> Box:
    lo, hi = root(x)
    return (1 + lo) / 2, (1 + hi) / 2


def edge(x: Box) -> Profile:
    return x, comp(x), exact(0), exact(0)


def g(h: F) -> F:
    return F(5, 4) - 4 * h + 5 * h**2


def orders(v: Profile) -> tuple[Profile, ...]:
    return tuple(sorted(set(permutations(v))))


def dot(x: Profile, y: Profile, side: int) -> F:
    return sum((a[side] * b[side] for a, b in zip(x, y, strict=True)), F(0))


def make() -> tuple[Point, ...]:
    tlo, thi = root(F(61, 242))
    a = weight(4 * tlo - F(224, 121))[0], weight(4 * thi - F(224, 121))[1]
    w = weight(F(178, 363))
    e, u = F(1, 64), F(4, 9)
    c = (exact(e), exact(u), exact(1 - e - u), exact(0))

    def y(h: F, z: F) -> F:
        return 3 * (F(1, 4) + h / 22 - z * e)

    def y_root(z: F) -> Box:
        def f(h: F) -> F:
            t = y(h, z)
            return t**2 + (1 - t) ** 2 + dot(c, c, 0) - g(h)

        lo, hi = F(1, 24), F(1, 22)
        require(f(lo) < 0 < f(hi), "y root bracket")
        for _ in range(35):
            m = (lo + hi) / 2
            if f(m) < 0:
                lo = m
            else:
                hi = m
        return lo, hi

    # f increases with h and decreases with z on the root box.
    require(
        F(7, 10) < y(F(1, 24), w[1]) < y(F(1, 22), w[0]) < F(3, 4), "y axial weight"
    )
    h = y_root(w[0])[0], y_root(w[1])[1]
    ah = y(h[0], w[1]), y(h[1], w[0])
    zero, cap = exact(0), exact(F(1, 22))
    return (
        (edge(a), edge((tlo, thi)), cap),
        (edge((tlo, thi)), edge(a), cap),
        (edge(weight(F(31, 64))), edge(exact(F(9, 16))), zero),
        (edge(ah), c, h),
        ((exact(F(1, 3)),) * 3 + (zero,), edge(w), cap),
        (edge(weight(F(79, 162))), edge(exact(F(5, 9))), zero),
        (edge(exact(F(17, 20))), edge(exact(F(11, 20))), zero),
    )


def move(x: Point, p: Perm, q: Perm) -> Point:
    a, c, h = x
    return tuple(a[p[j]] for j in range(N)), tuple(c[q[j]] for j in range(N)), h


def invert(p: Perm) -> Perm:
    return tuple(p.index(i) for i in range(N))


def relation(x: Point, y: Point) -> int:
    a, c, h = x
    b, d, k = y
    if dot(a, b, 1) + dot(c, d, 1) < F(1, 4) + h[0] * k[0]:
        return -1
    if dot(a, b, 0) + dot(c, d, 0) > F(1, 4) + h[1] * k[1]:
        return 1
    return 0  # Every unresolved pair is kept both as compatible and as unit.


def scores(c: Profile) -> tuple[int, ...]:
    # Interval differences, never break ties.
    def possible(j: int, k: int) -> bool:
        v = tuple(row[j] - row[k] for row in SCORE)
        return sum((w[coef >= 0] * coef for w, coef in zip(c, v, strict=True))) >= 0

    return tuple(j for j in range(N) if all(possible(j, k) for k in range(N)))


def nearest(a: Profile) -> tuple[int, ...]:
    return tuple(i for i, v in enumerate(a) if v[1] >= max(lo for lo, _ in a))


def indices(bits: int) -> tuple[int, ...]:
    out: list[int] = []
    while bits:
        low = bits & -bits
        out.append(low.bit_length() - 1)
        bits ^= low
    return tuple(out)


def parity(p: Perm) -> int:
    return sum(p[i] > p[j] for i in range(N) for j in range(i + 1, N)) % 2


def main() -> None:
    prototypes = make()
    keys: tuple[Key, ...] = tuple(
        (i, (b, d, h))
        for i, (a, c, h) in enumerate(prototypes)
        for b, d in product(orders(a), orders(c))
    )
    lookup = {key: i for i, key in enumerate(keys)}
    inv_maps: list[tuple[Perm, Perm]] = []
    for t, x in keys:
        a, c, _ = prototypes[t]
        p = next(p for p in P if tuple(a[k] for k in p) == x[0])
        q = next(p for p in P if tuple(c[k] for k in p) == x[1])
        inv_maps.append((invert(p), invert(q)))
    rel = {(i, t, x): relation(y, x) for i, y in enumerate(prototypes) for t, x in keys}
    compat: list[int] = [0] * len(keys)
    unit: list[int] = [0] * len(keys)
    for i, ((t, _), (p, q)) in enumerate(zip(keys, inv_maps, strict=True)):
        for j, (s, y) in enumerate(keys[:i]):
            status = rel[(t, s, move(y, p, q))]
            if status >= 0:
                compat[i] |= 1 << j
                compat[j] |= 1 << i
            if status == 0:
                unit[i] |= 1 << j
                unit[j] |= 1 << i

    cones = tuple(scores(c) for _, (_, c, _) in keys)
    owner = tuple(nearest(a) for _, (a, _, _) in keys)
    lenders = tuple(
        tuple(
            j
            for j in indices(unit[i])
            if 0 in cones[j] and set(owner[i]).intersection(owner[j])
        )
        for i in range(len(keys))
    )
    require(len(keys) == 1056, "pool count")
    print(
        "candidate unit types",
        Counter(
            (NAMES[i], NAMES[j]) for (i, j, _), s in rel.items() if s == 0 and i <= j
        ),
    )
    print(
        "candidate recycled loans",
        Counter(
            (NAMES[keys[i][0]], NAMES[keys[j][0]])
            for i, js in enumerate(lenders)
            for j in js
        ),
    )
    cores: set[tuple[int, ...]] = set()
    for i, (t, (_, c, _)) in enumerate(keys):
        for k in cones[i]:
            if k > 0:
                require(c[k][0] > 0, "anchor dedicated deletion")
        if not (set(cones[i]) - {0}):
            continue
        pi: tuple[int, ...] = (-1,) if t in WEAK or c[0] == exact(0) else lenders[i]
        for j in indices(unit[i]):
            if j >= i or not ((set(cones[i]) & set(cones[j])) - {0}):
                continue
            s, (_, d, _) = keys[j]
            pj: tuple[int, ...] = (-1,) if s in WEAK or d[0] == exact(0) else lenders[j]
            for v, w in product(pi, pj):
                ids = tuple(sorted({z for z in (i, j, v, w) if z >= 0}))
                if all(compat[b] & (1 << a) for b, a in product(ids, ids) if b != a):
                    cores.add(ids)
    core_types = Counter(tuple(sorted(keys[i][0] for i in c)) for c in cores)
    print(
        "base-frame cores",
        {tuple(NAMES[i] for i in types): n for types, n in sorted(core_types.items())},
    )
    require(core_types == {(2, 3, 4): 72, (5, 6): 72}, "unexpected core types/counts")
    trans: list[list[tuple[int, ...]]] = []
    axial = [tuple(lookup[(t, move(x, p, ID))] for t, x in keys) for p in P]
    for k, e in product(range(N), range(2)):
        q = next(p for p in P if p.index(0) == k and parity(p) == e)
        perm = tuple(lookup[(t, move(x, ID, q))] for t, x in keys)
        trans.append(sorted(tuple(sorted(perm[x] for x in c)) for c in cores))

    def minimum(c: tuple[int, ...]) -> tuple[int, ...]:
        return min(tuple(sorted(p[x] for x in c)) for p in axial)

    mutated = argv[1:] == ["--mutate"]
    require(mutated or not argv[1:], "usage: pool.py [--mutate]")

    def join(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        return mutated or all(
            x == y or (compat[x] & (1 << y)) != 0 for x, y in product(a, b)
        )

    def search(
        domains: list[list[tuple[int, ...]]],
    ) -> tuple[tuple[int, ...], ...] | None:
        if not domains:
            return ()
        i = min(range(len(domains)), key=lambda k: len(domains[k]))
        rest = domains[:i] + domains[i + 1 :]
        for c in domains[i]:
            ans = search([[b for b in d if join(c, b)] for d in rest])
            if ans is not None:
                return (c, *ans)
        return None

    representatives = sorted({minimum(c) for c in cores})
    print("base representatives", len(representatives))
    for core in representatives:
        ds = [[b for b in d if join(core, b)] for d in trans[1:]]
        ans = search(ds)
        require(ans is None, f"eight-frame candidate: {core}, {ans}")
    print("no eight-frame obstruction in the outward pool")


if __name__ == "__main__":
    main()
