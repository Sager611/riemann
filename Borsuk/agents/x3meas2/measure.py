"""Exact event-volume polynomials, with angles in units of 60 degrees."""

# ruff: noqa: D103, INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import pairwise, permutations, product

import cut_control
import shape_check
from four_check import (
    AXIS,
    Instance,
    Ray,
    det,
    dot,
    fork,
    geometry,
    mul,
    spin,
    step,
    transverse,
)

type Affine = tuple[Q, int]
type Edge = tuple[int, int]
type Menu = tuple[Affine, tuple[int, ...]]
type Polynomial = tuple[Q, Q, Q, Q]


def need(*, ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError(reason)


def value(z: Affine, d: Q) -> Q:
    return z[0] + z[1] * d


def plus_angles(
    degrees: tuple[int, ...], slopes: tuple[int, ...],
) -> tuple[Affine, ...]:
    return tuple((Q(a, 60), b) for a, b in zip(degrees, slopes, strict=True))


def menus(rays: tuple[Affine, ...]) -> tuple[Menu, ...]:
    # d ranges over (0,1); the endpoint checks prove a constant order on that range.
    ks = tuple(value(t, Q(1, 2)) // 2 for t in rays)
    rs = tuple((a - 2 * k, b) for (a, b), k in zip(rays, ks, strict=True))
    ends = sorted({(Q(0), 0), (Q(2), 0), *rs}, key=lambda z: value(z, Q(1, 2)))
    need(ok=ends[0] == (0, 0) and ends[-1] == (2, 0), reason="residue range")
    out: list[Menu] = []
    for left, u in pairwise(ends):
        w = u[0] - left[0], u[1] - left[1]
        need(ok=w[0] >= 0 and sum(w) >= 0 and w != (0, 0), reason="event order changes")
        # Event at u belongs to the preceding open cell; no test phase is sampled.
        slots = tuple(
            (k - int(value(r, Q(1, 2)) < value(u, Q(1, 2)))) % 3
            for k, r in zip(ks, rs, strict=True)
        )
        out.extend(
            (w, tuple(order[j] for j in slots)) for order in permutations(range(3))
        )
    return tuple(out)


def volume(
    owners: tuple[int, ...],
    angles: tuple[Affine, ...],
    edges: frozenset[Edge],
    frozen: tuple[tuple[int, int], ...] = (),
) -> Polynomial:
    rows = tuple(
        tuple(t for j, t in zip(owners, angles, strict=True) if j == k)
        for k in range(3)
    )
    offsets = [0, 0, 0]
    positions = []
    for k in owners:
        positions.append((k, offsets[k]))
        offsets[k] += 1
    total = [Q(0)] * 4
    for abc in product(*(menus(r) for r in rows)):
        labels = tuple(abc[k][1][j] for k, j in positions)
        if any(labels[i] != c for i, c in frozen) or any(
            labels[u] != 0 and labels[u] == labels[v] for u, v in edges
        ):
            continue
        for i, j, k in product(range(2), repeat=3):
            total[i + j + k] += abc[0][0][i] * abc[1][0][j] * abc[2][0][k]
    a, b, c, d = total
    return a / 1728, b / 1728, c / 1728, d / 1728


def axis(k: int) -> Ray:
    # 60-degree rotation = -120-degree inverse.
    v = AXIS
    for _ in range(k % 6):
        v = mul(Q(-1), step(step(v)))
    return v


def physical(
    g: Instance, rays: tuple[Ray, ...], angles: tuple[Affine, ...],
) -> Polynomial:
    for p, v in zip(g.pts, rays, strict=True):
        w = transverse(p)
        need(ok=det(w, v) == 0 and dot(w, v) > 0, reason="fixture bearing")
    need(
        ok=all({j, 3, 4} <= ls for j, ls in zip(g.owners, g.lists, strict=True)),
        reason="actual lists",
    )
    need(ok=all(g.owners[u] != g.owners[v] for u, v in g.far), reason="cross fixture")
    return volume(g.owners, angles, g.far)


def four() -> None:
    g = geometry(fork())
    angles = plus_angles((0, 0, 120, 120, 240, 240), (0,) * 6)
    masses = physical(g, (axis(0),) * 2 + (axis(2),) * 2 + (axis(4),) * 2, angles)
    need(ok=masses == (Q(1, 3), 0, 0, 0), reason="four-blocker volume")
    need(
        ok=volume(g.owners, angles, g.far, ((0, 1), (1, 2))) == (0,) * 4,
        reason="four-blocker frozen",
    )
    ext = (*g.pts[2][:2], *spin(transverse(g.pts[2]), Q(-1, 500)))
    h = geometry((*g.pts, ext), top=Q(99877701, 10**8))
    need(ok=h.far == g.far | {(0, 6)}, reason="irregular geometry")
    rays = (*(transverse(p) for p in g.pts), spin(axis(2), Q(-1, 500)))
    extended = physical(h, rays, (*angles, (Q(2), -1)))
    need(ok=extended == (Q(1, 3), Q(-2, 27), 0, 0), reason="irregular volume")
    print("irregular extension", extended)  # noqa: T201
    print("four-blocker (unfrozen):", masses[0])  # noqa: T201


def physical_shapes() -> None:
    for three in (False, True):
        g = shape_check.fixture(three=three)
        turn = Q(1, 40)
        if three:
            degs = (0, 120, 60, 180, 180, 300, 240, 0)
            shift = (0, 1, 0, 1, 0, 1, 0, 1)
        else:
            degs = (0, 60, 180, 240, 180, 240, 0, 60)
            shift = (0,) * 8
        rays = tuple(
            spin(axis(a // 60), turn * b) for a, b in zip(degs, shift, strict=True)
        )
        mass = physical(g, rays, plus_angles(degs, shift))
        target = (Q(3, 8), Q(-1, 216), 0, 0) if three else (Q(5, 12), 0, 0, 0)
        need(ok=mass == target, reason="eight-point control volume")
        print("shape", three, mass)  # noqa: T201
    g = cut_control.fixture()
    turn = Q(641, 1000)
    e = spin(AXIS, turn)
    mass = physical(
        g, (AXIS, step(AXIS), e, step(e)), plus_angles((0, 120, 60, 180), (0, 0, 1, 1)),
    )
    need(ok=mass == (Q(11, 18), 0, 0, 0), reason="signed cut control volume")
    print("cut control", mass)  # noqa: T201


def cube(*, mutate: bool) -> None:
    base = (330, 90, 150, 270, 0, 60, 180, 240)
    edges = frozenset((i, 4 + j) for i, j in product(range(4), repeat=2) if i != j)
    for three in (False, True):
        o = (0, 0, 2, 2, 1, 1, 1, 1) if three else (0,) * 4 + (1,) * 4
        need(
            ok=volume(o, plus_angles(base, (0,) * 8), edges) == (0,) * 4,
            reason="limiting abstract blocker",
        )
        d = (0, 0, 0, 0, 0, 0, -1 if not mutate else 1, 0)
        mass = volume(o, plus_angles(base, d), edges)
        target = Q(1, 216 if three else 72)
        need(ok=mass == (0, target, 0, 0), reason="wrong perturbed-cube volume")
        print("abstract cube", three, mass, "d = perturbation / 60 degrees")  # noqa: T201


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    four()
    physical_shapes()
    cube(mutate=args.mutate)
