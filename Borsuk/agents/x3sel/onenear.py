"""Exact asymmetric lower-row wide-star contact pin (F10)."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from sys import stdout

from adaptive import census
from fans import Edge, require
from loans import neighbours
from packed import colours, det, options, triangles
from skew import CUT, LOW, ZERO, Plane, Position, _d2, _integers, _sq, orbit
from stars import spin
from third import Instance


def _scale(a: Q, p: Plane) -> Plane:
    return a * p[0], a * p[1]


def sample() -> tuple[Position, ...]:
    """Unequal W contact gaps; exactly equilateral b bearings on three leaves."""
    unit = Q(1), ZERO
    g = Q(1237, 1000)
    p = _scale(Q(11_031, 20_000), unit)
    contacts = tuple((*u, ZERO, ZERO) for u in (p, spin(p, g), spin(spin(p, g), g)))
    x = _scale(Q(485, 1000), spin(unit, Q(3, 16)))
    y = _scale(Q(-1), spin(unit, Q(7, 30)))
    b = Q(251, 1000)
    leaves = tuple(
        (*_scale(a, y), c, d)
        for a, (c, d) in zip(
            (Q(485, 1000), Q(3815, 10000), Q(485, 1000)),
            orbit((b, b)),
            strict=True,
        )
    )
    return (*contacts, (*x, b, ZERO), *leaves)


def certify(points: tuple[Position, ...]) -> tuple[Instance, Q]:
    """Check the asymmetric contact Gram and all actual lists at raw cap 1."""
    s, ps = _integers(points)
    top = s * s
    cs, pts = ps[:3], ps[3:]
    w = tuple(p[:2] for p in cs)
    require(
        all(det(x, y) > 0 for x, y in zip(w, (*w[1:], w[0]), strict=True)),
        "contacts strictly surround origin",
    )
    rad = _sq(w[0])
    r = Q(rad, top)
    require(LOW <= r <= CUT and all(_sq(p) == rad for p in w), "radius")
    require(all(_sq(p[:2]) + _sq(p[2:]) <= rad for p in pts), "ball")
    require(all(16 * _sq(p[2:]) > top for p in pts), "patch depth")
    require(all(_d2(p, q) <= top for p, q in combinations(ps, 2)), "diameter cap")
    nearest = tuple(tuple(_d2(x, p) for p in cs) for x in pts)
    require(all(a.count(min(a)) == 1 for a in nearest), "strict owners")
    owners = tuple(a.index(min(a)) for a in nearest)
    actual = tuple(
        frozenset(range(5)) - {i for i, d in enumerate(a) if 10**6 * d >= 998001 * top}
        for a in nearest
    )
    require(all(o in a for o, a in zip(owners, actual, strict=True)), "own lists")
    es: set[Edge] = {
        (i, j)
        for i, j in combinations(range(len(pts)), 2)
        if 10**6 * _d2(pts[i], pts[j]) >= 998001 * top
    }
    return Instance(pts, es, owners, neighbours(es, len(pts)), actual), r


def _pin(ins: Instance) -> bool:
    _, opts = options(ins.points, ins.owners, ins.adj)
    return all(not ((fs[0].r3 | fs[0].r4) & 1) for fs in triangles(opts, ins.adj))


def _main(*, mutate: bool) -> None:
    pts = sample()
    ins, r = certify(pts)
    require(ins.owners == (0, 2, 2, 2), "star owners")
    require(ins.edges == {(0, 1), (0, 2), (0, 3)}, "exact star")
    require(_pin(ins), "wide leaves force centre contact")
    _, opts = options(ins.points, ins.owners, ins.adj)
    fs = next(triangles(opts, ins.adj))
    deleted = tuple(tuple(sorted(set(range(5)) - a)) for a in ins.lists)
    stdout.write(
        f"F10 r={r}; deletions={deleted}; {dict(census(ins))}; "
        f"repair={colours(fs, ins.owners, 0)}\n",
    )
    if mutate:
        for i in range(4, len(pts)):
            sub, _ = certify(pts[:i] + pts[i + 1 :])
            require(not _pin(sub), "remove a leaf and centre reserve becomes possible")
        stdout.write("Every single leaf deletion unpins the centre.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="replay every leaf deletion",
    )
    _main(mutate=parser.parse_args().mutate)
