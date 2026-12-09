"""Exact common-cap verifier for a specified subsystem of (M)."""

import argparse
import json
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path

Ray = tuple[int, ...]
N = 7
ALL = (1 << N) - 1
C = Q(433, 625)
GAMMA = 1 - 2 * C * C
SCALE = 1 << 40
LIMIT = 100_000


class UnverifiedCut(ValueError):
    def __init__(self, masks: tuple[int, ...], indices: tuple[int, ...], count: int) -> None:
        super().__init__(f"not certified at branch {count}: forbidden masks {masks}")
        self.masks = masks
        self.indices = indices


def dot(a: Ray, b: Ray) -> int:
    return sum(x * y for x, y in zip(a, b, strict=True))


def le_dot(a: Ray, b: Ray, bound: Q) -> bool:
    """Dot after normalization, at a strictly negative rational bound."""
    z = dot(a, b)
    return z < 0 and z * z >= bound * bound * dot(a, a) * dot(b, b)


def shared_ok(a: Ray, b: Ray) -> bool:
    z = dot(a, b)
    return z >= 0 or z * z <= C * C * dot(a, a) * dot(b, b)


def neg(u: Ray) -> Ray:
    return tuple(-t for t in u)


def solve(a: list[list[Q]], b: list[Q]) -> list[Q] | None:
    """Exact Gaussian elimination (a and b overwritten)."""
    for i in range(len(b)):
        k = next((k for k in range(i, len(b)) if a[k][i]), -1)
        if k < 0:
            return None
        a[i], a[k] = a[k], a[i]
        b[i], b[k] = b[k], b[i]
        d = a[i][i]
        for j in range(i, len(b)):
            a[i][j] /= d
        b[i] /= d
        for k in range(len(b)):
            if k == i or not a[k][i]:
                continue
            d = a[k][i]
            for j in range(i, len(b)):
                a[k][j] -= d * a[i][j]
            b[k] -= d * b[i]
    return b


def outside_ball(g: list[list[Q]], face: tuple[int, ...]) -> bool:
    """Is the convex hull of these outward-rescaled rays disjoint from c B?"""
    for m in range(1, len(face) + 1):
        for x, *rest in combinations(face, m):
            a = [[g[y][z] - g[y][x] - g[x][z] + g[x][x] for z in rest] for y in rest]
            b = [g[x][x] - g[x][y] for y in rest]
            s = solve(a, b.copy())
            if (
                s is not None and sum(s) <= 1 and all(t >= 0 for t in s)
                and g[x][x] - sum(t * r for t, r in zip(b, s, strict=True)) <= C * C
            ):
                return False
    return True


def outward_gram(rays: list[Ray]) -> list[list[Q]]:
    lower = [Q(isqrt(dot(r, r) * SCALE**2), SCALE) for r in rays]
    return [[dot(r, s) / (d * e) for s, e in zip(rays, lower, strict=True)] for r, d in zip(rays, lower, strict=True)]


def check_caps(data: list[tuple[Ray, int]], max_size: int = N) -> None:
    # i-th cap forbids exactly the labels in omit[i].
    rays = [r for r, _ in data]
    omit = [m for _, m in data]
    g = outward_gram(rays)
    neigh: list[set[int]] = [set() for _ in rays]
    for i, j in combinations(range(len(rays)), 2):
        if not le_dot(rays[i], rays[j], -GAMMA):
            neigh[i].add(j)
    count = 0
    finals = 0

    def dfs(face: tuple[int, ...], covered: int, future: set[int]) -> None:
        nonlocal count, finals
        coverable = covered
        for j in future:
            coverable |= omit[j]
        if coverable != ALL:
            return
        for j in sorted(future):
            merged = covered | omit[j]
            if merged == covered:
                continue
            nxt = (*face, j)
            for i in face:
                other = 0
                for k in nxt:
                    if k != i:
                        other |= omit[k]
                if other & omit[i] == omit[i]:
                    break
            else:
                count += 1
                if count > LIMIT:
                    raise ValueError(f"frontier at {count} with forbidden masks {[omit[i] for i in nxt]}")
                if len(nxt) >= 3 and not outside_ball(g, nxt):
                    finals += merged == ALL
                    continue
                if merged == ALL:
                    raise UnverifiedCut(tuple(omit[i] for i in nxt), nxt, count)
                if len(nxt) < max_size:
                    dfs(nxt, merged, future & neigh[j])

    dfs((), 0, set(range(len(data))))
    scope = "All cuts" if max_size == N else f"All cuts through size {max_size}"
    print(f"{scope} pass on {len(data)} caps; {count} tested branches, {finals} hull-pruned full unions.")


def ray(row: list[int]) -> Ray:
    if type(row) is not list or len(row) != N or any(type(v) is not int or abs(v) >= 10**10 for v in row):
        raise ValueError("invalid integer ray")
    if not any(row) or sum(row) != 0:
        raise ValueError("ray must be nonzero and in H")
    return tuple(row)


def load(
    path: Path, sizes: set[int], centres: set[int], triple_masks: set[int] | None = None,
) -> list[tuple[Ray, int]]:
    if not sizes <= {2, 3, 4, 5, 6} or not centres <= {2, 3}:
        raise ValueError("unsupported mask sizes")
    if triple_masks is not None and (3 not in centres or any(not 0 < m < ALL or m.bit_count() != 3 for m in triple_masks)):
        raise ValueError("invalid three-label mask list")
    if path.stat().st_size > 70_000:
        raise ValueError("input too long")
    data = json.loads(path.read_text(encoding="utf-8"))
    if type(data) is not dict or set(data) != {"axes", "z", "w"} or len(data["axes"]) != N:
        raise ValueError("invalid table or wrong number of axes")
    v = [ray(row) for row in data["axes"]]
    mandatory = [(v[i], 1 << i) for i in range(N)] + [(neg(v[i]), ALL ^ (1 << i)) for i in range(N)]
    zs = {str(m) for m in range(1, ALL) if m.bit_count() in centres
          and (m.bit_count() != 3 or triple_masks is None or m in triple_masks)}
    ws = {str(m) for m in range(1, ALL) if m.bit_count() in sizes}
    if set(data["z"]) != zs or set(data["w"]) != ws:
        raise ValueError("incorrect centre or face mask set")
    for mask in sorted(zs, key=int):
        m, u = int(mask), ray(data["z"][mask])
        mandatory.extend([(u, m), (neg(u), ALL ^ m)])
    for mask in sorted(ws, key=int):
        m, row = int(mask), data["w"][mask]
        a = [i for i in range(N) if m & (1 << i)]
        if type(row) is not list or len(row) != len(a) or any(type(w) is not int or not 0 < w < 10**9 for w in row):
            raise ValueError("invalid positive weight row")
        r = tuple(sum(v[i][j] * w for i, w in zip(a, row, strict=True)) for j in range(N))
        if dot(r, r) == 0:
            raise ValueError("zero face ray")
        mandatory.append((r, m))
    return mandatory


def mixed_orbit_masks() -> list[tuple[int, int, int]]:
    cuts = []
    for p in range(1,ALL):
        if p.bit_count() != 2:
            continue
        out = [1<<i for i in range(N) if not p&(1<<i)]
        for s in out:
            h, *t = [i for i in out if i != s]
            for j in t:
                pair = h | j
                cuts.append((p | s, p | pair, ALL ^ (s | pair)))
    if len(cuts) != 315:
        raise ValueError("wrong mixed orbit count")
    return cuts


def check_skeleton(data: list[tuple[Ray, int]], with_orbit: bool = False) -> None:
    # The cap rays are negatives of mandatory rays; flipping all signs keeps distances.
    for (r, a), (s, b) in combinations(data, 2):
        if a | b == ALL and not le_dot(r, s, -GAMMA):
            raise ValueError(f"disjoint palettes overlap: {a}, {b}")
    boolean = {m:r for r,m in data[:126]}
    radial = {m:r for r,m in data[126:]}
    cuts = [[radial[a | (1<<j)] for j in range(N) if not a&(1<<j)]
            for a in range(1,ALL) if a.bit_count() in (2,3,4)]
    cuts += [[boolean[ALL ^ (a ^ (1<<j))] for j in range(N) if a&(1<<j)]
             for a in range(1,ALL) if a.bit_count() == 4]
    if with_orbit:
        cuts += [[boolean[m] for m in masks] for masks in mixed_orbit_masks()]
    for i, cut in enumerate(cuts):
        if outside_ball(outward_gram(cut), tuple(range(len(cut)))):
            raise ValueError(f"skeleton hull unresolved at cut {i}")
    print(f"All pair constraints and {len(cuts)} skeleton multiway cuts pass on {len(data)} caps.")


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("--faces", default="3")
    cli.add_argument("--centres", default="")
    cli.add_argument("--masks", nargs="+", type=int)
    cli.add_argument("--skeleton", action="store_true")
    cli.add_argument("--orbit", action="store_true")
    cli.add_argument("--max-size", type=int, choices=range(2,N+1))
    args = cli.parse_args()
    faces, centres = {int(i) for i in args.faces}, {int(i) for i in args.centres}
    if args.orbit and not args.skeleton:
        raise ValueError("--orbit requires --skeleton")
    if args.skeleton and (faces != {2,3,4,5} or centres != {2,3} or args.masks is not None):
        raise ValueError("skeleton requires the full variable set")
    mandatory = load(args.path, faces, centres, None if args.masks is None else set(args.masks))
    for (r, a), (s, b) in combinations(mandatory, 2):
        if a & b and not shared_ok(r, s):
            raise ValueError(f"pair fails: mandatory masks {a}, {b}")
    if args.skeleton:
        check_skeleton(mandatory, args.orbit)
    if not args.skeleton or args.max_size is not None:
        check_caps([(neg(r), a) for r, a in mandatory], args.max_size or N)


if __name__ == "__main__":
    main()
