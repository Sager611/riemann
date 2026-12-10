"""Exact four-blocker and split-turn controls, with direct half-open fan replay."""

# ruff: noqa: D103, INP001
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from sys import stdout

type Ray = tuple[Q, Q]
type Point = tuple[Q, Q, Q, Q]
type Edge = tuple[int, int]
ZERO, AXIS = (Q(0), Q(0)), (Q(1), Q(0))
CUT, LOW, T2 = Q(226000, 679999), Q(1521, 5000), Q(998001, 10**6)
R, A, B = Q(5657, 10000), Q(5069, 10000), Q(251, 1000)
COLOURS = frozenset(range(5))


def need(ok: bool, why: str) -> None:  # noqa: FBT001
    """Fail closed, also under -O."""
    if not ok:
        raise ValueError(why)


def transverse(p: Point) -> Ray:
    return p[2], p[3]


def det(p: Ray, q: Ray) -> Q:
    return p[0] * q[1] - p[1] * q[0]


def dot(p: Ray, q: Ray) -> Q:
    a, b = p
    c, d = q
    return a * c + b * d - (a * d + b * c) / 2


def step(p: Ray) -> Ray:
    a, b = p
    return -b, a - b


def orbit(p: Ray) -> tuple[Ray, Ray, Ray]:
    return p, step(p), step(step(p))


def mul(k: Q, p: Ray) -> Ray:
    return k * p[0], k * p[1]


def spin(p: Ray, t: Q) -> Ray:
    a, b = p
    c, s = (1 - 3 * t * t) / (1 + 3 * t * t), 2 * t / (1 + 3 * t * t)
    return c * a + s * (a - 2 * b), c * b + s * (2 * a - b)


def dist(p: Point, q: Point) -> Q:
    a, b, c, d = (x - y for x, y in zip(p, q, strict=True))
    return dot((a, b), (a, b)) + dot((c, d), (c, d))


def _owner(p: Point, refs: tuple[Point, ...]) -> int:
    ds = tuple(dist(p, q) for q in refs)
    m = min(ds)
    need(ds.count(m) == 1, "strict nearest owners")
    return ds.index(m)


@dataclass(frozen=True, slots=True)
class Instance:
    """Patch geometry after normalizing by sqrt(top); exterior is the contacts."""

    pts: tuple[Point, ...]
    owners: tuple[int, ...]
    far: frozenset[Edge]
    lists: tuple[frozenset[int], ...]
    r: Q


def geometry(patch: tuple[Point, ...], *, top: Q | None = None) -> Instance:
    refs = tuple((*mul(R, p), *ZERO) for p in orbit(AXIS))
    pts = refs + patch
    all_d = tuple(dist(p, q) for p, q in combinations(pts, 2))
    if top is None:
        top = max(all_d)
    need(len(set(pts)) == len(pts) and top > 0, "positive scale and distinct points")
    need(max(all_d) == top <= 1, "exact diameter")
    r = R * R / top
    need(LOW <= r <= CUT, "radius band")
    need(all(dist(p, (*ZERO, *ZERO)) <= R * R for p in pts), "enclosing ball")
    need(
        all(16 * dot(transverse(p), transverse(p)) > top for p in patch),
        "strict patch depth",
    )
    owners = tuple(_owner(p, refs) for p in patch)
    far = frozenset(
        (i, j)
        for i, j in combinations(range(len(patch)), 2)
        if dist(patch[i], patch[j]) >= T2 * top
    )
    actual = tuple(
        COLOURS - {j for j, c in enumerate(refs) if dist(p, c) >= T2 * top}
        for p in patch
    )
    need(all(o in a for o, a in zip(owners, actual, strict=True)), "actual own colour")
    return Instance(patch, owners, far, actual, r)


def _patterns(rays: tuple[Ray, ...], owner: int) -> tuple[tuple[int, ...], ...]:
    if not rays:
        return ((),)
    out = set()
    for s in rays:
        sectors = orbit(s)
        bins = tuple(
            next(
                k
                for k in range(3)
                if det(sectors[k], ray) >= 0 > det(sectors[(k + 1) % 3], ray)
            )
            for ray in rays
        )
        out.update(
            tuple(order[k] for k in bins) for order in permutations((owner, 3, 4))
        )
    return tuple(sorted(out))


def _repair(g: Instance, frozen: dict[int, int]) -> tuple[int, ...] | None:
    parts = tuple(tuple(i for i, j in enumerate(g.owners) if j == k) for k in range(3))
    rows = tuple(
        _patterns(tuple(transverse(g.pts[i]) for i in vs), k)
        for k, vs in enumerate(parts)
    )
    for menu in product(*rows):
        cs = dict(zip(sum(parts, ()), sum(menu, ()), strict=True))
        if any(cs[i] != c for i, c in frozen.items()):
            continue
        if all(c in g.lists[i] for i, c in cs.items()) and all(
            cs[i] != cs[j] for i, j in g.far
        ):
            return tuple(cs[i] for i in range(len(g.pts)))
    return None


def fork() -> tuple[Point, ...]:
    """Two close anchors; four essential blockers with only two third bearings."""
    v, w = orbit(mul(B, AXIS))[1:]
    u0, u1 = (spin(AXIS, t) for t in (Q(1, 40), Q(-1, 40)))
    return (
        (*mul(Q(-67, 250), u0), Q(467, 1000), Q(0)),
        (*mul(Q(-67, 250), u1), Q(467, 1000), Q(0)),
        (*mul(A, u0), *v),
        (*mul(A, u1), *v),
        (*mul(A, u0), *w),
        (*mul(A, u1), *w),
    )


def split_turn() -> tuple[Point, ...]:
    """One co-bearing pair has different moderate far targets in different owners."""
    e0, e1, e2 = orbit(AXIS)
    tau = Q(9, 250)
    h = Q(2899, 10000)
    return (
        (*mul(A, spin(e0, -tau)), B, Q(0)),
        (*mul(A, spin(e0, tau)), B, Q(0)),
        (*mul(A, spin(e1, tau)), h / 2, h),
        (*mul(A, spin(e2, -tau)), -h / 2, -h),
    )


def main() -> None:
    """Check exact geometry, actual colours and allowed repairs."""
    pts = fork()
    ins = geometry(pts)
    frozen = {0: 3, 1: 4}
    need(ins.owners == (2, 1, 0, 0, 0, 0), "fork owners")
    need(ins.far == {(0, 2), (0, 4), (1, 3), (1, 5)}, "split four-edge fork")
    need(all(a == COLOURS for a in ins.lists), "full actual lists")
    v, w = transverse(pts[2]), transverse(pts[4])
    need(v == transverse(pts[3]) and w == transverse(pts[5]), "co-bearing")
    need(step(v) == w, "120-degree tie")
    need(_repair(ins, frozen) is None, "frozen orders fail")
    plain, shared = _repair(ins, {}), _repair(ins, {0: 3, 1: 3})
    need(plain is not None and shared is not None, "adaptive repairs")
    stdout.write(f"Fork r={ins.r}; unfrozen {plain}; shared reserve {shared}\n")
    for i in range(len(pts)):
        held = {j - int(j > i): c for j, c in frozen.items() if j != i}
        res = _repair(geometry(pts[:i] + pts[i + 1 :], top=R * R / ins.r), held)
        need(res is not None, "every patch deletion repairs frozen test")
        stdout.write(f"Drop {i}: {res}\n")
    g = geometry(split_turn())
    need(g.owners == (0, 0, 1, 2) and g.far == {(0, 2), (1, 3)}, "split-turn graph")
    need(all(a == COLOURS for a in g.lists), "split-turn actual lists")
    v = transverse(g.pts[0])
    need(
        v == transverse(g.pts[1])
        and all(dot(v, transverse(p)) == 0 for p in g.pts[2:]),
        "same bearing and two right angles",
    )
    p = _repair(g, {})
    need(p is not None, "split turn repairs")
    stdout.write(f"Split-turn r={g.r}; adaptive repair {p}\n")


if __name__ == "__main__":
    main()
