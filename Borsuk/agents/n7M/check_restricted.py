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


def check_caps(data: list[tuple[Ray, int]]) -> None:
    # i-th cap forbids exactly the labels in omit[i].
    rays = [r for r, _ in data]
    omit = [m for _, m in data]
    lower = [Q(isqrt(dot(r, r) * SCALE**2), SCALE) for r in rays]
    g = [[dot(r, s) / (d * e) for s, e in zip(rays, lower, strict=True)] for r, d in zip(rays, lower, strict=True)]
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
                    raise ValueError(f"not certified at branch {count}: forbidden masks {[omit[i] for i in nxt]}")
                dfs(nxt, merged, future & neigh[j])

    dfs((), 0, set(range(len(data))))
    print(f"All cuts pass on {len(data)} caps; {count} tested branches, {finals} hull-pruned full unions.")


def ray(row: list[int]) -> Ray:
    if type(row) is not list or len(row) != N or any(type(v) is not int or abs(v) >= 10**10 for v in row):
        raise ValueError("invalid integer ray")
    if not any(row) or sum(row) != 0:
        raise ValueError("ray must be nonzero and in H")
    return tuple(row)


def load(path: Path, sizes: set[int], centres: set[int]) -> list[tuple[Ray, int]]:
    if not sizes <= {2, 3, 4, 5, 6} or not centres <= {2, 3}:
        raise ValueError("unsupported mask sizes")
    if path.stat().st_size > 70_000:
        raise ValueError("input too long")
    data = json.loads(path.read_text(encoding="utf-8"))
    if type(data) is not dict or set(data) != {"axes", "z", "w"} or len(data["axes"]) != N:
        raise ValueError("invalid table or wrong number of axes")
    v = [ray(row) for row in data["axes"]]
    mandatory = [(v[i], 1 << i) for i in range(N)] + [(neg(v[i]), ALL ^ (1 << i)) for i in range(N)]
    zs = {str(m) for m in range(1, ALL) if m.bit_count() in centres}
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


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("--faces", default="3")
    cli.add_argument("--centres", default="")
    args = cli.parse_args()
    mandatory = load(args.path, {int(i) for i in args.faces}, {int(i) for i in args.centres})
    for (r, a), (s, b) in combinations(mandatory, 2):
        if a & b and not shared_ok(r, s):
            raise ValueError(f"pair fails: mandatory masks {a}, {b}")
    check_caps([(neg(r), a) for r, a in mandatory])


if __name__ == "__main__":
    main()
