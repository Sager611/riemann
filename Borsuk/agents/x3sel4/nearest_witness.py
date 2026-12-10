"""Exact lower-band near-conflict placement and all half-open fan menus."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from sys import stdout

from mixed_check import _core
from mixed_check import _require as _need

# Last two coordinates use the unit basis (1,0), (-1/2,sqrt(3)/2).
type Ray = tuple[Q, Q]
type Point = tuple[Q, Q, Q, Q]
type Fan = tuple[int, ...]
OWNERS = (0,) * 3 + (1,) * 3 + (2,) * 2
COLORS = frozenset(range(5))
R = Q(69, 125)
T2 = Q(999, 1000) ** 2
L = Q(51, 200)
Z = Q(0)
U, V = R * Q(272, 353), R * Q(225, 353)
CONTACTS: tuple[Point, ...] = ((U, V, Z, Z), (Z, -R, Z, Z), (-U, V, Z, Z))
X = Q(302, 625)
Y = Q(23, 1000)
QX = L * Q(199, 200)
PATCH: tuple[Point, ...] = (
    (X, Y, L, Z),
    (Q(1, 100), Z, Z, L),
    (Q(1, 100), Z, -L, -L),
    (Z, Q(-1, 100), L, Z),
    (Z, Q(-1, 100), Z, L),
    (Z, Q(-1, 100), -L, -L),
    (-X, Y, L, QX),
    (Q(-1, 100), Z, -L, -QX),
)


def _n2(p: Point) -> Q:
    a, b, x, y = p
    return a * a + b * b + x * x + y * y - x * y


def _d2(a: Point, b: Point) -> Q:
    return _n2((a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]))


def _det(a: Ray, b: Ray) -> Q:
    return a[0] * b[1] - a[1] * b[0]


def _orbit(a: Ray) -> tuple[Ray, ...]:
    out = [a]
    for _ in range(5):
        x, y = out[-1]
        out.append((x - y, x))
    return tuple(out)


def _menus(owner: int) -> tuple[Fan, ...]:
    rays = tuple((p[2], p[3]) for p, i in zip(PATCH, OWNERS, strict=True) if i == owner)
    events = sorted({u for r in rays for u in _orbit(r)})
    fans = []
    for event in events:
        sides = _orbit(event)[::2]
        cells = tuple(
            next(
                j
                for j in range(3)
                if _det(sides[j], r) >= 0 and _det(r, sides[(j + 1) % 3]) > 0
            )
            for r in rays
        )
        for labels, _half in product(((owner, 3, 4), (owner, 4, 3)), range(2)):
            fans.append(tuple(labels[j] for j in cells))
    return tuple(fans)


def _geometry() -> tuple[frozenset[int], ...]:
    _need(Q(1521, 5000) <= R * R < Q(329, 1000), "lower radius")
    _need(all(_n2(p) == R * R for p in CONTACTS), "contact norms")
    _need(U > 0 and 0 < V < R, "positive barycentric centre")
    _need(all(_n2(p) <= R * R for p in PATCH), "ball")
    _need(all(_d2(a, b) <= 1 for a, b in combinations(CONTACTS + PATCH, 2)), "diameter")
    for p, i in zip(PATCH, OWNERS, strict=True):
        _need(_n2((Z, Z, p[2], p[3])) > Q(1, 16), "patch depth")
        _need(
            all(
                _d2(p, CONTACTS[i]) < _d2(p, q)
                for j, q in enumerate(CONTACTS)
                if j != i
            ),
            "strict nearest owner",
        )
    lists = tuple(
        COLORS - {j for j, q in enumerate(CONTACTS) if _d2(p, q) >= T2} for p in PATCH
    )
    for i, li in zip(OWNERS, lists, strict=True):
        _need({i, 3, 4} <= li, "actual admissible colours")
    return lists


def _run(*, mutate: bool) -> None:
    menus, lists = tuple(_menus(i) for i in range(3)), _geometry()
    deleted = tuple(tuple(sorted(COLORS - li)) for li in lists)
    _need(deleted == ((2,), (), (), (), (), (), (0,), ()), "frozen exterior deletions")
    far = tuple(
        (a, b)
        for a, b in combinations(range(len(PATCH)), 2)
        if _d2(PATCH[a], PATCH[b]) >= T2
    )
    _need(far == ((0, 6),), "sole near-conflict edge")
    a, b = PATCH[0], PATCH[6]
    _need(b[2] > b[3] > 0 and a[3] == 0 < a[2], "unique nearest ray at angle <60")
    _need(PATCH[7][2:] == (-b[2], -b[3]), "soft owner needs reserves")
    low, high = (3, 0, 4, 3, 1, 4, 3, 2), (3, 0, 4, 3, 1, 4, 4, 2)
    for p in permutations(range(3)):
        count = wins = 0
        assignments: set[Fan] = set()
        for f, g, h in product(*(menus[i] for i in p)):
            m = dict(zip(p, (f, g, h), strict=True))
            row = m[0] + m[1] + m[2]
            count += 1
            assignments.add(row)
            wins += all(row[i] != row[j] for i, j in far) and all(
                c in li for c, li in zip(row, lists, strict=True)
            )
        _need(low in assignments and high in assignments, "both orders occur")
        _need((wins, count, len(assignments)) == (10_752, 13_824, 216), "menu census")
        stdout.write(
            f"{p}: {wins}/{count} menus, {len(assignments)} distinct triples\n",
        )
    repair = low if mutate else high
    _need(all(repair[i] != repair[j] for i, j in far), "reserve switch did not repair")
    _need(
        all(c in li for c, li in zip(repair, lists, strict=True)),
        "actual lists reject repair",
    )
    stdout.write(f"r={R**2}; far={far}; deletions={deleted}; repair={repair}\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--mutate", action="store_true")
    mode.add_argument("--abstract", action="store_true")
    args = p.parse_args()
    if args.abstract:
        _core(
            ((0, 120, 240), (53, 173, 293), (-60, 72)),
            frozenset(
                (
                    (0, 6),
                    (0, 7),
                    (1, 3),
                    (1, 5),
                    (1, 6),
                    (2, 6),
                    (2, 7),
                    (4, 7),
                ),
            ),
        )
    else:
        _run(mutate=args.mutate)
