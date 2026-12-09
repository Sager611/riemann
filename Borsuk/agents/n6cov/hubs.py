#!/usr/bin/env python3
"""Exact rational geometry and branch checking for the 12-hub pilot."""
from collections.abc import Sequence
from fractions import Fraction as F
from itertools import combinations, permutations, product
from random import Random

type Vec = tuple[F, ...]
type Point = tuple[str, Vec, Vec]  # identifier, axial barycentrics, transverse b
type Branch = tuple[int, int, int]  # point index, nearest contact, cone (-1 low)

AXES: tuple[Vec, ...] = tuple(tuple(F(i == j) for j in range(3)) for i in range(3))
H: tuple[Vec, ...] = tuple(tuple(F(x) for x in h) for h in product((1, -1), repeat=3) if h[0]*h[1]*h[2] == 1)


def dot(a: Sequence[F], b: Sequence[F]) -> F:
    return sum((x*y for x, y in zip(a, b, strict=True)), start=F(0))


def points() -> list[Point]:
    ps: list[Point] = [(f"p{i}", tuple(F(i == j) for j in range(4)), (F(0),)*3) for i in range(4)]
    for i, u in enumerate(AXES):
        for s in (1, -1):
            ps.append((f"e{i}:{s}", (F(1, 2), F(1, 2), F(0), F(0)), tuple(s*x/2 for x in u)))
            ps.append((f"k{i}:{s}", (F(1, 2), F(1, 2), F(0), F(0)), tuple(s*(F(1, 3)-x/2) for x in u)))
    for s in (1, -1):
        ps.append((f"x:{s}", (F(4, 7), F(0), F(3, 7), F(0)), (F(2*s, 7),)*3))
    for i, j in permutations(range(3), 2):
        ps.append((f"y{i}{j}", (F(0), F(2, 3), F(0), F(1, 3)), tuple((x-y)/3 for x, y in zip(AXES[i], AXES[j], strict=True))))
    return ps


def gram(x: Point, y: Point) -> F:
    return dot(x[1], y[1])+2*dot(x[2], y[2])


def check(ps: Sequence[Point]) -> set[tuple[int, int]]:
    if any(len(a) != 4 or len(b) != 3 or min(a) < 0 or sum(a) != 1 or gram(p, p) != 1 for p in ps for _, a, b in (p,)):
        raise ValueError("incorrect contact, norm or dimension")
    gs = {(i, j): gram(ps[i], ps[j]) for i, j in combinations(range(len(ps)), 2)}
    if min(gs.values()) < 0:
        raise ValueError("inadmissible pair")
    return {ij for ij, g in gs.items() if g == 0}


def rotate(s: int, x: int, y: int, z: int) -> tuple[Vec, ...]:
    # Quaternion rotation; common positive norm-square denominator omitted.
    r0 = tuple(map(F, (s*s+x*x-y*y-z*z, 2*(x*y-s*z), 2*(x*z+s*y))))
    r1 = tuple(map(F, (2*(x*y+s*z), s*s-x*x+y*y-z*z, 2*(y*z-s*x))))
    r2 = tuple(map(F, (2*(x*z-s*y), 2*(y*z+s*x), s*s-x*x-y*y+z*z)))
    return tuple(tuple(dot(r, h) for r in (r0, r1, r2)) for h in H)


def solve(ps: Sequence[Point], unit: set[tuple[int, int]], fan: Sequence[Vec]) -> dict[Branch, int] | None:
    domains: dict[Branch, set[int]] = {}
    for k, (_, a, b) in enumerate(ps):
        high = dot(b, b) >= F(25, 1024)
        scores = tuple(dot(b, f) for f in fan) if high else ()
        cones = tuple(c for c, m in enumerate(scores) if m == max(scores)) if high else (-1,)
        for i, t in enumerate(a):
            if t == max(a):
                for j in cones:
                    domains[k, i, j] = {i, j+3} if j > 0 else {i}
    adj: dict[Branch, list[Branch]] = {k: [] for k in domains}
    for a, b in combinations(domains, 2):
        if tuple(sorted((a[0], b[0]))) in unit and domains[a] & domains[b]:
            adj[a].append(b)
            adj[b].append(a)

    def search(d: dict[Branch, set[int]], forced: list[Branch]) -> dict[Branch, int] | None:
        while forced:
            a = forced.pop()
            for b in adj[a]:
                if not d[a] & d[b]:
                    continue
                d[b] = d[b]-d[a]
                if not d[b]:
                    return None
                if len(d[b]) == 1:
                    forced.append(b)
        for a, cs in d.items():
            if len(cs) == 2:
                for c in sorted(cs):
                    r = search(d | {a: {c}}, [a])
                    if r is not None:
                        return r
                return None
        return {a: next(iter(cs)) for a, cs in d.items()}

    return search(domains.copy(), [a for a in domains if len(domains[a]) == 1])


def main() -> None:
    ps = points()
    unit = check(ps)
    if solve(ps, unit, H) is not None:
        raise ValueError("expected aligned failure")
    print(f"exact geometry: {len(ps)} points, {len(unit)} unit pairs; diagonal frame fails")
    rng = Random(902)
    for k in range(1, 257):
        q = tuple(rng.randrange(-40, 41) for _ in range(4))
        if not any(q):
            continue
        r = solve(ps, unit, rotate(*q))
        if r is not None:
            print("first exact survivor:", k, q)
            print(" ".join(f"{ps[a][0]}/{i}/{j}->{c}" for (a, i, j), c in r.items()))
            return
    print("no survivor in this exact 256-frame pilot; no assertion on untested frames")


if __name__ == "__main__":
    main()
