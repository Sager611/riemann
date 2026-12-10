"""Exact three-contact controls for both residual soft-hard gates."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from sys import stdout

from nearest_witness import (
    COLORS,
    CONTACTS,
    QX,
    T2,
    Fan,
    L,
    Point,
    R,
    Ray,
    X,
    Y,
    Z,
    _d2,
    _det,
    _n2,
    _need,
    _orbit,
)

OWNERS = (0,) * 3 + (1,) * 3 + (2,) * 3
SIZE = len(OWNERS) + len(CONTACTS)
A: tuple[Point, ...] = ((X, Y, L, Z), (X, Y, Z, L), (Q(377, 1000), Y, -L, -L))
POLE: Point = (-X, Y, L, QX)
B0 = Q(127, 1000)
C_LEAF = Q(-1, 100)


def _placement(*, coincident: bool) -> tuple[Point, ...]:
    phase = (B0, -4 * B0 / 3) if coincident else (L, Z)
    b = tuple((Z, C_LEAF, *ray) for ray in _orbit(phase)[::2])
    oy: Ray = (Q(-1, 10), Q(-29, 100))
    first = oy if coincident else (-L, -QX + Q(1, 1000))
    second = tuple(Q(21, 20) * v for v in oy) if coincident else (-L, -QX - Q(1, 1000))
    g, h = second
    return (*A, *b, POLE, (C_LEAF, Z, *first), (2 * C_LEAF, Z, g, h))


def _dot(x: Ray, y: Ray) -> Q:
    a, b = x
    c, d = y
    return a * c + b * d - (a * d + b * c) / 2


def _ray(p: Point) -> Ray:
    return p[2], p[3]


def _nearest(ray: Ray, triple: tuple[Ray, ...]) -> int:
    vals = tuple(_dot(ray, p) ** 2 / _dot(p, p) for p in triple)
    # Compare signed, squared projections; all three rays have positive length.
    signed = tuple(
        v if _dot(ray, p) > 0 else -v for p, v in zip(triple, vals, strict=True)
    )
    best = max(signed)
    _need(signed.count(best) == 1, "strict nearest ray in control")
    return signed.index(best)


def _menus(rays: tuple[Ray, ...], owner: int) -> tuple[Fan, ...]:
    events = set()
    for ray in rays:
        for a, b in _orbit(ray):
            scale = abs(a or b)  # Positive scaling preserves the oriented bearing.
            events.add((a / scale, b / scale))
    fans = []
    for event in sorted(events):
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


def _geometry(patch: tuple[Point, ...]) -> tuple[frozenset[int], ...]:
    _need(Q(1521, 5000) <= R**2 < Q(161, 500), "radius")
    _need(all(_n2(p) == R**2 for p in CONTACTS), "contact norms")
    (u, v, _, _), (a, b, _, _), (u2, v2, _, _) = CONTACTS
    _need(u > 0 and u2 == -u and 0 < v == v2 and a == 0 and b == -R, "centre weights")
    _need(len(set(CONTACTS + patch)) == SIZE, "distinct points")
    _need(all(_n2(p) <= R**2 for p in patch), "ball")
    _need(
        all(_d2(p, q) <= 1 for p, q in combinations(CONTACTS + patch, 2)),
        "diameter cap",
    )
    _need(all(_d2(p, q) < T2 for p, q in combinations(CONTACTS, 2)), "frozen exterior")
    lists = []
    for p, i in zip(patch, OWNERS, strict=True):
        _need(_dot(_ray(p), _ray(p)) > Q(1, 16), "patch depth")
        d = tuple(_d2(p, q) for q in CONTACTS)
        _need(all(d[i] < d[j] for j in range(3) if j != i), "strict owners")
        valid = COLORS - {j for j, v in enumerate(d) if v >= T2}
        _need({i, 3, 4} <= valid, "actual own and reserve colours")
        lists.append(valid)
    return tuple(lists)


def _gate(*, coincident: bool, mutate: bool) -> None:
    patch = _placement(coincident=coincident)
    lists = _geometry(patch)
    far = frozenset(
        (a, b) for a, b in combinations(range(9), 2) if _d2(patch[a], patch[b]) >= T2
    )
    deleted = tuple(tuple(sorted(COLORS - li)) for li in lists)
    _need(far == {(0, 6), (1, 6), (2, 6)}, "exact far edges")
    _need(deleted == ((2,), (2,), (), (), (), (), (0,), (), ()), "exterior deletions")
    rays = tuple(_ray(p) for p in patch)
    _need(
        rays[:3] == _orbit(rays[0])[::2] and rays[3:6] == _orbit(rays[3])[::2],
        "hard triples",
    )
    _need(
        (0, 6) in far and _nearest(rays[6], rays[:3]) == 0,
        "soft-hard nearest conflict",
    )
    _need(
        all(
            _dot(rays[6], ray) < 0
            and 4 * _dot(rays[6], ray) ** 2 > _dot(rays[6], rays[6]) * _dot(ray, ray)
            for ray in rays[7:]
        ),
        "pole conflicts with contact arc",
    )
    _need(_dot(rays[7], rays[8]) > 0, "leaves fit contact")
    if coincident:
        _need(_det(rays[7], rays[8]) == 0, "co-bearing group")
        a, b = rays[7]
        _need(0 < a - b / 2 < -b / 5 and b < 0, "bearing in (270,285)")
        _need(
            _nearest(rays[7], rays[3:6]) == 0 and _dot(rays[7], rays[5]) > 0,
            "B0 nearest, B2 angle <97",
        )
        _need(
            all(
                (_nearest(rays[i], rays[:3]), i) not in far
                and (_nearest(rays[i], rays[3:6]) + 3, i) not in far
                for i in (7, 8)
            ),
            "safe nearest competitor",
        )
    else:
        _need(_det(rays[7], rays[8]) != 0, "distinct leaves")

    def compatible(soft: tuple[int, ...]) -> frozenset[tuple[int, int]]:
        return frozenset(
            (i, j)
            for i, j in product(range(3), range(3, 6))
            if (i, j) not in far
            and all((i, k) not in far and (j, k) not in far for k in soft)
        )

    _need(not compatible((6,)), "control reaches empty pole domain")
    menus = tuple(_menus(rays[3 * i : 3 * i + 3], i) for i in range(3))
    wins = 0
    witness: Fan | None = None
    for order in permutations(range(3)):
        saved: set[Fan] = set()
        count = passed = 0
        for first, second, third in product(*(menus[i] for i in order)):
            rows = dict(zip(order, (first, second, third), strict=True))
            row = rows[0] + rows[1] + rows[2]
            count += 1
            if all(row[i] != row[j] for i, j in far) and all(
                c in li for c, li in zip(row, lists, strict=True)
            ):
                passed += 1
                saved.add(row)
        stdout.write(f"{order}: {passed}/{count}; {len(saved)} distinct repairs\n")
        expected = (9216, 27648, 72) if coincident else (13824, 41472, 144)
        _need((passed, count, len(saved)) == expected, "all-menu census")
        wins += passed
        witness = min(saved)
    _need(
        witness is not None and witness[6] == (3 if mutate else 2),
        "pole must contact",
    )
    stdout.write(f"r={R**2}; far={sorted(far)}; deletions={deleted}\n")
    stdout.write(
        f"H(leaf1)={sorted(compatible((7,)))}; H(leaf2)={sorted(compatible((8,)))}; "
        f"H(both)={sorted(compatible((7, 8)))}; repair={witness}; sum passes={wins}\n",
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--co-bearing", action="store_true")
    p.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    _gate(coincident=args.co_bearing, mutate=args.mutate)
