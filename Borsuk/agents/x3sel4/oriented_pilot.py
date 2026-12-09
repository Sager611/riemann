"""Bounded search for one abstract mixed core surviving the claimed geometry filters."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations, product
from math import acos, asin, cos, degrees, radians, sqrt
from random import Random
from sys import stdout

type Edge = tuple[int, int]
ORIENT = (0, 0, 0, 1, 1, 1, 2, 2, 2)


def _shift(a: int, b: int) -> int:
    return (a-b+180) % 360-180


def _near_to_middle(e: Edge, f: Edge, rays: tuple[int, ...]) -> bool:
    for near, middle in ((e, f), (f, e)):
        for i in (0, 1):
            h0, h1 = rays[near[i]], rays[middle[i]]
            x, y = rays[near[1-i]], rays[middle[1-i]]
            for sign in (-1, 1):
                u = (x-h0)*sign % 360
                v = (y-h1)*sign % 360
                if ((h1-h0)*sign % 360 == 120 and 37 <= u <= 60 and 60 <= v <= 120-u):
                    return True
    return False


def _masks(groups: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    choices = tuple(
        sorted({tuple(p[(a-s) % 360//120] for a in group) for s in group for p in permutations((i, 3, 4))})
        for i, group in enumerate(groups)
    )
    return tuple(a+b+c for a, b, c in product(*choices))


def _angle_rows() -> tuple[tuple[float, tuple[float, ...]], ...]:
    result: list[tuple[float, tuple[float, ...]]] = []
    for i in range(81):
        r = .3042+(.329-.3042)*i/80
        c = r-.0625
        psi = degrees(asin((1-2*r)/(2*sqrt(r*c))))
        m = degrees(acos(1-1/(2*r)))
        row = []
        for a in range(91):
            q = (.998001-2*r+.125*cos(radians(a)))/(2*c)
            row.append(-1000. if q > 1 else min(m, 2*psi+degrees(acos(q))))
        row.append(m)
        result.append((r, tuple(row)))
    return tuple(result)


@lru_cache(maxsize=2)
def _turns(n: int) -> dict[tuple[int, int], int]:
    return {
        (i, c): sum(1 << k for k in range(1 << n) if ((k>>i)&1) == ((ORIENT[i]-c)%3 == 2))
        for i in range(n) for c in range(3) if c != ORIENT[i]
    }


def _compatible(
    far: set[Edge], a: dict[Edge, int], away: dict[tuple[int, int], int],
) -> int:
    shallow = {i for e in far if a[e] <= 90 for i in e}
    models = -1
    for e in far:
        i, j = e
        u, v = away[i, ORIENT[j]], away[j, ORIENT[i]]
        d = a[e]
        if d <= 120:
            models &= u | v
        if d <= 95 or (d <= 97 and j in shallow):
            models &= u
        if d <= 95 or (d <= 97 and i in shallow):
            models &= v
        if not models:
            break
    return models


def _run(*, trials: int) -> None:
    rand = Random(81)
    gap_rows = _angle_rows()

    @lru_cache(maxsize=12000)
    def gap(a: int, b: int, c: int) -> float | None:
        return next((r for r, row in gap_rows if row[a]+row[b]+row[c] >= 360.), None)

    for _ in range(trials):
        delta = rand.randrange(61)
        m = rand.choice((2, 3))
        c = tuple(sorted(rand.sample(range(360), m)))
        groups = ((0, 120, 240), (delta, delta+120, delta+240), c)
        rays = sum(groups, ())
        n = len(rays)
        masks = _masks(groups)
        if any(mask[6:] == (2,)*m for mask in masks):
            continue
        shifts = {(x,y): _shift(rays[x], rays[y]) for x,y in combinations(range(n), 2)}
        angles = {e: abs(v) for e, v in shifts.items() if ORIENT[e[0]] != ORIENT[e[1]] and abs(v) >= 37}
        edgeids = {e: ORIENT[e[0]]+ORIENT[e[1]]-1 for e in angles}
        clash = {e: sum(1<<k for k,v in enumerate(masks) if v[e[0]] == v[e[1]]) for e in angles}
        pair = set()
        triple = set()
        for e, f in combinations(angles, 2):
            (x,y), (z,w) = e,f
            both_near = max(angles[e], angles[f]) <= 60
            if both_near and edgeids[e] != edgeids[f]:
                pair.add(frozenset((e,f)))
                continue
            if edgeids[e] == edgeids[f] and abs(_shift(rays[x], rays[z])) >= 120 and abs(_shift(rays[y], rays[w])) >= 120:
                if (both_near or _near_to_middle(e, f, rays) or
                        (min(angles[e], angles[f]) <= 60 <= max(angles[e], angles[f]) <= 84 and shifts[e]*shifts[f] < 0)):
                    pair.add(frozenset((e,f)))
        for x,y,z in combinations(range(n), 3):
            tri = frozenset(((x,y), (y,z), (x,z)))
            if tri <= angles.keys():
                triple.add(tri)
        if delta >= 37:
            for i in range(3):
                triple.add(frozenset(((i,i+3), (i,3+(i-1)%3), ((i+1)%3,i+3))))
        away = _turns(n)
        for _ in range(3):
            edges: set[Edge] = set()
            free = list(angles)
            live = (1<<len(masks))-1
            limits = [91,91,91]
            last_radius = 0.
            while free:
                e = max(free, key=lambda f: (live & clash[f]).bit_count()+rand.randrange(16))
                free.remove(e)
                lim = limits.copy()
                i = edgeids[e]
                lim[i] = min(lim[i], angles[e])
                radius = gap(*sorted(lim))
                if radius is None or not _compatible(edges|{e}, angles, away):
                    continue
                limits, last_radius = lim, radius
                free = [f for f in free if frozenset((e,f)) not in pair and all(frozenset((e,f,k)) not in triple for k in edges)]
                edges.add(e)
                live &= ~clash[e]
                if live:
                    continue
                for remove in sorted(edges):
                    if all(any(p[i] == p[j] for i,j in edges-{remove}) for p in masks):
                        edges.remove(remove)
                models = _compatible(edges, angles, away)
                chosen = (models & -models).bit_length()-1
                stdout.write(f"{groups=} {last_radius=} {chosen=} far={sorted(edges)}\n")
                return
    stdout.write(f"No core in {trials} bounded heuristic trials.\n")


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=400)
    _run(trials=parser.parse_args().trials)
