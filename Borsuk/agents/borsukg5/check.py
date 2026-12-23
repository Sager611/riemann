"""Exact two-triangle obstruction; coordinates in an oblique Q(sqrt(3)) basis."""

import sys
from fractions import Fraction as Q
from itertools import combinations, product
from typing import Literal

type Vec = tuple[Q, ...]
# Coordinates are Vec / sqrt(3) iff the flag is set.
type Point = tuple[Vec, bool]
type Mutation = Literal["none", "weight", "cutoff", "thickness"]


def require(label: str, *, ok: bool) -> None:
    if not ok:
        raise ValueError(label)


def dot(a: Vec, b: Vec) -> Q:
    return (
        sum((a[i] * b[i] for i in range(4)), Q(0))
        - (a[0] * b[1] + a[1] * b[0] + a[2] * b[3] + a[3] * b[2]) / 2
    )


def le_zero(a: Q, b: Q) -> bool:
    """a + b/sqrt(3) <= 0."""
    if a >= 0 and b >= 0:
        return a == b == 0
    if a <= 0 and b <= 0:
        return True
    if a > 0:
        return 3 * a * a <= b * b
    return b * b <= 3 * a * a


def affine_rank(points: list[Vec]) -> int:
    rows = [[*p, Q(1)] for p in points]
    rank = 0
    for col in range(5):
        pivot = next((i for i in range(rank, 5) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(rank + 1, 5):
            f = rows[i][col] / rows[rank][col]
            rows[i] = [rows[i][j] - f * rows[rank][j] for j in range(5)]
        rank += 1
    return rank


def run(mutation: Mutation) -> None:
    a, b = Q(11, 20), Q(1, 5)
    r = a * a + b * b
    e = Q(1, 256) if mutation != "thickness" else Q(1, 128)
    cutoff = Q(81, 100) if mutation != "cutoff" else Q(82, 100)
    d = 1 + 2 * e
    contacts: list[Vec] = [
        (a, Q(0), b, Q(0)),
        (Q(0), a, b, Q(0)),
        (-a, -a, b, Q(0)),
        (b, Q(0), Q(0), a),
        (b, Q(0), -a, -a),
    ]
    triangles: list[Vec] = [
        (Q(1), Q(0), Q(0), Q(0)),
        (Q(0), Q(1), Q(0), Q(0)),
        (Q(-1), Q(-1), Q(0), Q(0)),
        (Q(0), Q(0), Q(1), Q(0)),
        (Q(0), Q(0), Q(0), Q(1)),
        (Q(0), Q(0), Q(-1), Q(-1)),
    ]
    weights = [19 if mutation != "weight" else 20, 51, 51, 44, 44]
    denom = 209
    require(
        "positive normalized balance", ok=sum(weights) == denom and min(weights) > 0
    )
    require(
        "weighted centre",
        ok=all(
            sum(w * p[k] for w, p in zip(weights, contacts, strict=True)) == 0
            for k in range(4)
        ),
    )
    require("unique contact representation", ok=affine_rank(contacts) == len(contacts))
    require("contact sphere", ok=all(dot(p, p) == r for p in contacts))
    require(
        "interior branches", ok=all(dot(p, p) / 3 == Q(1, 3) < r for p in triangles)
    )
    sites: list[Point] = [(p, True) for p in triangles] + [(p, False) for p in contacts]
    edges: set[tuple[int, int]] = set()
    for i, j in combinations(range(len(sites)), 2):
        (p, ps), (q, qs) = sites[i], sites[j]
        a0 = dot(p, p) / (3 if ps else 1) + dot(q, q) / (3 if qs else 1)
        b0 = -2 * dot(p, q)
        if ps == qs:
            a0 += b0 / (3 if ps else 1)
            b0 = Q(0)
        require(f"compatibility {i},{j}", ok=le_zero(a0 - 1, b0))
        require(f"distinctness {i},{j}", ok=not le_zero(a0, b0))
        if le_zero(1 - a0, -b0):
            edges.add((i, j))
        if j < len(triangles):
            require(
                f"strict clique {i},{j}", ok=not le_zero(a0 - (d * cutoff) ** 2, b0)
            )
    expected = {
        (i, j) for i, j in combinations(range(len(triangles)), 2) if i // 3 == j // 3
    }
    require("exact two-witness incidence and unit diameter", ok=edges == expected)
    require("fixed separated guards", ok=1 / d > Q(1, 2))
    require("contact-radius band", ok=Q(1, 3) < r / d**2 < r < Q(3, 8))
    sys.stdout.write("55 pairs, six exact branches, five independent contacts; pass\n")


def check_slab_probe() -> None:
    r, m = Q(3093, 10000), 8192
    h0 = Q(999, 1000) - r - Q(1, 4)
    c, s = Q(m * m - 1, m * m + 1), Q(2 * m, m * m + 1)
    d2 = 2 * (1 - c)
    require("contact slack", ok=h0 > 0 and 5 * r / 8 < h0**2)
    require("positive separation", ok=Q(1, 5000) ** 2 < d2 < Q(1, 4096) ** 2)
    require("unit additions", ok=c * c + s * s == 1 and 0 < 2 * c - 1 < 1)
    require("interior additions", ok=(Q(1, 2) + Q(1, 4096)) ** 2 < r)
    require("diameter after additions", ok=Q(999, 1000) < (1 - Q(1, 4096)) ** 2)
    require("three-colour repair", ok=5 * r / 2 < Q(9, 10) ** 2)
    require("joint cross-group margin", ok=Q(3, 4) < (Q(9, 10) - Q(1, 2048)) ** 2)
    require("absolute height range", ok=Q(9, 160) > Q(4, 25) ** 2)
    sys.stdout.write(
        "Single-slab obstruction and three-colour repair constants; pass\n"
    )


def check_macro_probe(*, mutate_ratio: bool = False) -> None:
    r, lam, rho = Q(9, 25), Q(1, 1000), Q(1, 10**14)
    ratios = [Q(1, 5)] * 3 + [Q(1, 5) if mutate_ratio else Q(11, 50)]
    require("macro residual radius", ok=Q(3, 10) < r < Q(3, 8))
    require(
        "no four-contact balance",
        ok=all(
            sum(k * s for k, s in zip(ratios, signs, strict=True)) != 0
            for signs in product((-1, 1), repeat=4)
        ),
    )
    first, second, third, fourth = ratios
    require("positive five-contact balance", ok=abs(second + third - fourth) < first)
    for k in ratios:
        c2 = r * k * k / (1 + k * k)
        require("vertical component", ok=Q(1, 100) < c2 < Q(13, 100) ** 2)
        require("horizontal component", ok=Q(58, 100) ** 2 < r - c2 < Q(589, 1000) ** 2)
        require("unit chord component", ok=Q(99, 100) ** 2 < 1 - c2)
    require("single-ball failure", ok=Q(99, 100) - Q(589, 1000) > Q(2, 5))
    near = Q(999, 1000)
    require(
        "short contact colour", ok=2 * r + 2 * r / 3 + 2 * Q(13, 100) ** 2 < near**2
    )
    require("short other colour", ok=Q(84, 100) + 4 * lam < near)
    require("inter-group compatibility", ok=r + Q(42, 100) ** 2 < (1 - 2 * lam) ** 2)
    require("interior appended witnesses", ok=(Q(42, 100) + 2 * lam) ** 2 < r)
    require("appended witness sign", ok=Q(13, 100) * lam < Q(99, 100))
    require("mixed score slack", ok=Q(1, 25) + Q(10, 49) < Q(1, 4))
    require("thick radius bound", ok=Q(2, 5) * Q(29, 50) ** 2 < Q(367, 1000) ** 2)
    require("scaled hull margin", ok=Q(49, 50) / 25 - rho > Q(1, 49))
    require("two-packet variance margin", ok=4 * rho < Q(1, 2_000_000) ** 2)
    sys.stdout.write("Tetrahedral stars and quantitative macro bounds; pass\n")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == []:
        run("none")
        check_slab_probe()
        check_macro_probe()
    elif args == ["weight"]:
        run("weight")
    elif args == ["cutoff"]:
        run("cutoff")
    elif args == ["thickness"]:
        run("thickness")
    elif args == ["macro-ratio"]:
        check_macro_probe(mutate_ratio=True)
    else:
        raise ValueError("unknown test")
