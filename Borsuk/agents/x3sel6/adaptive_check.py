"""Exact signed-gap replay, independently compared with actual-list fan menus."""

# ruff: noqa: D103, FBT001, INP001
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import combinations, product
from sys import stdout

from four_check import (
    AXIS,
    COLOURS,
    B,
    Instance,
    Point,
    Ray,
    det,
    dot,
    fork,
    geometry,
    mul,
    orbit,
    spin,
    step,
    transverse,
)

type Slot = tuple[int, ...]
type Fan = tuple[Slot, Slot, Slot]
type Pair = tuple[int, int]


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def ray_key(v: Ray) -> Ray:
    return mul(1 / max(map(abs, v)), v)


def half(v: Ray) -> int:
    return int(v[1] < 0 or (v[1] == 0 and v[0] < 0))


def angle_order(p: Ray, q: Ray) -> int:
    h = half(p) - half(q)
    d = det(p, q)
    return h if h else (d < 0) - (d > 0)


def gap(rays: set[Ray], *, mutate: bool = False) -> bool:
    vs = sorted({ray_key(v) for v in rays}, key=cmp_to_key(angle_order))
    return len(vs) <= 1 or any(
        det(p, q) <= 0 or (det(step(p), q) >= 0 if mutate else det(step(p), q) > 0)
        for p, q in zip(vs, vs[1:] + vs[:1], strict=True)
    )


def fans(g: Instance, owner: int) -> tuple[Fan, ...]:
    ids = tuple(i for i, j in enumerate(g.owners) if j == owner)
    rays = {i: ray_key(transverse(g.pts[i])) for i in ids}
    starts = {ray for v in rays.values() for ray in orbit(v)}
    out: set[Fan] = set()
    for start in starts:
        bins = orbit(start)
        slots = tuple(
            tuple(i for i in ids if det(p, rays[i]) >= 0 > det(q, rays[i]))
            for p, q in zip(bins, bins[1:] + bins[:1], strict=True)
        )
        require(tuple(sorted(sum(slots, ()))) == ids, "half-open partition")
        out.add((slots[0], slots[1], slots[2]))
    return tuple(sorted(out)) if out else (((), (), ()),)


def unordered(fan: Fan) -> Fan:
    a, b, c = sorted(fan)
    return a, b, c


def joins(g: Instance, left: Slot, right: Slot) -> bool:
    return any((min(i, j), max(i, j)) in g.far for i, j in product(left, right))


def valid(g: Instance, colours: tuple[int, ...]) -> bool:
    return all(c in ls for c, ls in zip(colours, g.lists, strict=True)) and all(
        colours[i] != colours[j] for i, j in g.far
    )


@dataclass(frozen=True, slots=True)
class Replay:
    """Counts at one choice of third owner, plus an actual repair if one exists."""

    partitions: tuple[int, int, int]
    signed_orders: int
    passes: int
    repair: tuple[int, ...] | None


def _repair(
    g: Instance,
    first: list[int],
    fs: tuple[Fan, ...],
    k: int,
) -> tuple[int, ...] | None:
    for c in fs:
        cs = first.copy()
        for colour, cell in ((3, c[0]), (4, c[k])):
            for i in cell:
                cs[i] = colour
        trial = tuple(cs)
        if valid(g, trial):
            return trial
    return None


def replay(g: Instance, third: int, *, mutate: bool = False) -> Replay:
    all_fans = [fans(g, i) for i in range(3)]
    first, second = [i for i in range(3) if i != third]
    a_fans = sorted({unordered(f) for f in all_fans[first]})
    b_fans = sorted({unordered(f) for f in all_fans[second]})
    c_fans = all_fans[third]
    test_count = pass_count = 0
    repair: tuple[int, ...] | None = None
    c_ids = tuple(i for i, o in enumerate(g.owners) if o == third)
    for a, b in product(a_fans, b_fans):
        slots = {(i, j): a[i] + b[j] for i, j in product(range(3), repeat=2)}
        safe = [pair for pair in slots if not joins(g, a[pair[0]], b[pair[1]])]
        forb = {
            q: {transverse(g.pts[t]) for t in c_ids if joins(g, s, (t,))}
            for q, s in slots.items()
        }
        for q, z in combinations(safe, 2):
            if q[0] == z[0] or q[1] == z[1]:
                continue
            for k in (1, 2):
                test_count += 1
                first_colours = list(g.owners)
                for colour, pair in ((3, q), (4, z)):
                    for i in slots[pair]:
                        first_colours[i] = colour
                tags = forb[q] | {orbit(v)[3 - k] for v in forb[z]}
                actual = _repair(g, first_colours, c_fans, k)
                require(
                    gap(tags, mutate=mutate) == (actual is not None),
                    "gap disagrees with actual-list fans",
                )
                if actual is not None:
                    pass_count += 1
                    repair = actual if repair is None else min(repair, actual)
    parts = (len(a_fans), len(b_fans), len({unordered(f) for f in c_fans}))
    return Replay(parts, test_count, pass_count, repair)


def irregular() -> tuple[Point, ...]:
    ps = fork()
    w = mul(B, spin(orbit(AXIS)[1], Q(-1, 500)))
    return (*ps, (ps[2][0], ps[2][1], *w))


def main() -> None:
    """Replay every legal partition pair; test actual lists and strict ties."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="Accept a 120° gap.")
    ns = parser.parse_args()
    for label, patch in (("fork", fork()), ("irregular", irregular())):
        g = geometry(patch)
        extra = label == "irregular"
        require(g.r == Q(32001649, 99877701), "fixed exact radius and diameter")
        require(g.owners == (2, 1, 0, 0, 0, 0) + ((0,) if extra else ()), "owners")
        expected_edges = {(0, 2), (0, 4), (1, 3), (1, 5)}
        if extra:
            expected_edges.add((0, 6))
            u, v, w = (transverse(patch[i]) for i in (6, 2, 4))
            require(det(u, v) > 0 and step(v) == w, "irregular span > 120°")
            require(dot(u, v) > 0 and det(w, u) < 0, "irregular arc orientation")
        require(g.far == expected_edges, "fixture far graph")
        require(all(ls == COLOURS for ls in g.lists), "full actual lists")
        stdout.write(f"{label}: r={g.r}, far={sorted(g.far)}\n")
        for third in range(3):
            out = replay(g, third, mutate=ns.mutate)
            require(out.passes > 0, "adaptive fixture failure")
            stdout.write(
                f"  third={third}: {out.partitions} partitions, "
                f"{out.passes}/{out.signed_orders} passing, repair={out.repair}\n",
            )


if __name__ == "__main__":
    main()
