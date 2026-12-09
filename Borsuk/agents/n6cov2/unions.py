#!/usr/bin/env python3
"""Exact cross-distance screen for permutations of the two tetrahedral anchors."""

# /// script
# dependencies = ["numpy"]
# ///
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from sys import argv

# Indices of large and small weights on the transverse and axial edges.
type Edge = tuple[int, int]
type Lift = tuple[Edge, Edge]
type Perm = tuple[int, ...]
type Poly = tuple[F, F, F, F]  # 1, t, a, t*a
type Vec = tuple[int, int, int]
LIFTS: tuple[Lift, ...] = (
    ((0, 1), (0, 1)),
    ((0, 1), (2, 3)),
    ((0, 2), (0, 1)),
    ((0, 3), (2, 3)),
    ((1, 2), (2, 1)),
    ((1, 3), (0, 3)),
)
T2 = F(61, 242)
A2_OFFSET = F(345, 484)
H: tuple[Vec, ...] = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def require(test: bool, message: str) -> None:
    if not test:
        raise SystemExit(message)


def sqrt_bounds(x: F) -> tuple[F, F]:
    lo, hi = F(0), F(1)
    require(lo <= x <= hi, "square root outside [0,1]")
    for _ in range(26):
        mid = (lo + hi) / 2
        if mid * mid <= x:
            lo = mid
        else:
            hi = mid
    return lo, hi


T_LO, T_HI = sqrt_bounds(T2)
A_LO = (1 + sqrt_bounds(4 * T_LO - F(224, 121))[0]) / 2
A_HI = (1 + sqrt_bounds(4 * T_HI - F(224, 121))[1]) / 2


def bounds(p: Poly) -> tuple[F, F]:
    vals = [
        p[0] + p[1] * t + p[2] * a + p[3] * t * a
        for t, a in product((T_LO, T_HI), (A_LO, A_HI))
    ]
    return min(vals), max(vals)


@cache
def sign(p: Poly) -> int:
    if not any(p):
        return 0
    lo, hi = bounds(p)
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise SystemExit(f"unresolved algebraic sign: {p}")


# A weight is c0 + c1*t + c2*a.
def weight(is_a: bool, large: bool) -> tuple[int, int, int]:
    s = 1 if large else -1
    return int(not large), (0 if is_a else s), (s if is_a else 0)


@cache
def dot(e: Edge, f: Edge, ei: bool, fi: bool) -> Poly:
    c0 = c1 = c2 = c3 = F(0)
    for i, j in product(range(2), repeat=2):
        if e[i] != f[j]:
            continue
        u, v, w = weight(ei, i == 0)
        x, y, z = weight(fi, j == 0)
        c0 += u * x + v * y * T2 - w * z * A2_OFFSET
        c1 += u * y + v * x + w * z
        c2 += u * z + w * x + w * z
        c3 += v * z + w * y
    return c0, c1, c2, c3


def slack(x: Lift, y: Lift, swap: bool, *, swap_x: bool = False) -> int:
    s = dot(x[0], y[0], swap_x, swap)
    t = dot(x[1], y[1], not swap_x, not swap)
    return sign((s[0] + t[0] - T2, s[1] + t[1], s[2] + t[2], s[3] + t[3]))


def place(x: Lift, p: Perm, q: Perm, swap: bool) -> Lift:
    e, f = x[::-1] if swap else x
    return ((p[e[0]], p[e[1]]), (q[f[0]], q[f[1]]))


def roll_scores(*, aligned: bool) -> tuple[tuple[int, ...], ...]:
    # Unnormalized matrix of the rotation with quaternion (20,1,1,1).
    w, s = 20, int(not aligned)
    d, b, c = w * w - s * s, 2 * s * (s - w), 2 * s * (s + w)
    rows = ((d, b, c), (c, d, b), (b, c, d))
    fan = tuple(
        tuple(sum(x * y for x, y in zip(r, f, strict=True)) for r in rows) for f in H
    )
    return tuple(
        tuple(sum(x * y for x, y in zip(h, f, strict=True)) for f in fan) for h in H
    )


def rolls(*, mutate: bool) -> None:
    scores = roll_scores(aligned=mutate)

    def winner(i: int, j: int, m: F) -> int:
        vals = [m * x + (1 - m) * y for x, y in zip(scores[i], scores[j], strict=True)]
        require(vals.count(max(vals)) == 1, f"non-strict roll at {(i, j, m)}")
        return vals.index(max(vals))

    require(all(winner(i, i, F(1)) == i for i in range(4)), "anchor cone changed")
    for i, j in permutations(range(4), 2):
        require(
            all(winner(i, j, m) == i for m in (F(3, 5), F(3, 4))),
            "strongly biased lift changed cone",
        )
    picks = []
    for i, j in ((1, 2), (2, 3), (3, 1)):
        win = winner(i, j, F(49, 100))
        require(
            win in (i, j) and win == winner(i, j, F(51, 100)),
            "near-midpoint edge not routed intact",
        )
        picks.append(win)
    require(picks == [1, 2, 3], "near-midpoint routes collide")
    d = F(11, 100)
    require(F(168, 1612) < d, "score drift")
    require(
        (1 + d) ** 2 / 6 - d * F(7, 10) - d * d > F(7, 80), "forced cone simplex bound"
    )
    require(F(1, 6) + F(7, 80) > T2, "forced cone gap")
    require(F(261, 242) - F(13, 25) > F(437, 794) > F(13, 25), "weak-axial cone gap")
    require(F(13, 25) ** 2 > T2, "strong-axial gap")
    print(f"exact: face edges 12,23,31 → {picks}; recycled and weak-axial gaps")


def diff_profile(e: Edge, axis: Edge, *, is_a: bool, s: int) -> Poly:
    p, q = F(0), F(0)
    for i, entry in enumerate(e):
        d = s * ((entry == axis[0]) - (entry == axis[1]))
        p += d if i else 0
        q += -d if i else d
    return p, (F(0) if is_a else q), (q if is_a else F(0)), F(0)


def mixed_screen(*, reflection: bool) -> None:
    edges = tuple(permutations(range(4), 2))
    remaining: list[tuple[Edge, Edge, F, F | None]] = []
    for al, tr in product(edges, repeat=2):
        lo: F = F(0)
        hi: F | None = None
        for e, f in LIFTS:
            tests: set[tuple[F, F]] = set()
            for axis, profile, axial in ((al, f, True), (tr, e, False)):
                for j, v in enumerate(axis):
                    if v in profile:
                        continue
                    s = 1 if j == 0 else -1
                    if reflection:
                        aa = diff_profile(f, al, is_a=True, s=-s)
                        bb = diff_profile(e, tr, is_a=False, s=-s)
                    elif axial:
                        aa = diff_profile(f, al, is_a=True, s=-s)
                        bb = diff_profile(e, tr, is_a=False, s=s)
                    else:
                        aa = diff_profile(e, tr, is_a=False, s=-s)
                        bb = diff_profile(f, al, is_a=True, s=-s)
                    tests.add((bounds(aa)[1], bounds(bb)[1]))
            for a, b in tests:
                if a > 0:
                    lo = max(lo, -b / a)
                elif a < 0:
                    hi = min(hi, -b / a) if hi is not None else -b / a
                elif b < 0:
                    hi = F(-1)
        possible = hi is None or (hi > 0 and lo <= hi)
        allowed = lo <= F(27, 100) or (reflection and (hi is None or hi >= F(37, 10)))
        if possible and allowed:
            remaining.append((al, tr, lo, hi))
            if "--verbose" in argv:
                print("mixed survivor", al, tr, lo, hi)
    mode = "Householder" if reflection else "rank-one rotation"
    require(not remaining, f"{len(remaining)} mixed {mode} axes not excluded")
    print(f"exact: all 144 oriented pairs of {mode} axes excluded")


def main() -> None:
    rolls(mutate="--mutate" in argv)
    require(A_LO > F(3, 5) and A_HI < F(3, 4), "axial large weight interval")
    require(T_LO > F(1, 2) and T_HI < F(51, 100), "transverse near-midpoint interval")
    require(
        min(F(3, 5) * F(1, 2), F(3, 5) ** 2, F(49, 100) * F(3, 5), 2 * F(49, 100) ** 2)
        > T2 + F(1, 25),
        "shared-colour slack",
    )
    require(
        all(slack(x, y, False) >= 0 for x, y in product(LIFTS, repeat=2)),
        "base not admissible",
    )
    perms = tuple(permutations(range(4)))
    counts = [0, 0]
    types: tuple[set[frozenset[Lift]], ...] = (set(), set())
    for swap, p, q in product((False, True), perms, perms):
        copy = [place(x, p, q, swap) for x in LIFTS]
        if all(slack(x, y, swap) >= 0 for x, y in product(LIFTS, copy)):
            counts[swap] += 1
            types[swap].add(frozenset(copy))
            if "--verbose" in argv:
                print("compatible", swap, p, q)
    require(
        counts == [4, 4] and [len(t) for t in types] == [2, 2],
        "placement count mismatch",
    )
    candidates = [
        (s, lifts)
        for s, group in enumerate(types)
        for lifts in sorted(group, key=sorted)
    ]
    blocks = [
        (i, j)
        for i, j in combinations(range(len(candidates)), 2)
        if any(
            slack(x, y, bool(candidates[j][0]), swap_x=bool(candidates[i][0])) < 0
            for x, y in product(candidates[i][1], candidates[j][1])
        )
    ]
    print(
        "exact: 4/576 preserve blocks, 4/576 swap blocks; two different lift sets each"
    )
    require(not blocks, f"combined union not admissible: {blocks}")
    distinct_count = len({(s, lift) for s, lifts in candidates for lift in lifts})
    print(f"exact: all four distinct placements coexist ({8 + distinct_count} points)")
    mixed_screen(reflection=True)
    mixed_screen(reflection=False)


if __name__ == "__main__":
    main()
