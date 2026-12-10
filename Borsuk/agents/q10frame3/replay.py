"""Exact rational enclosures and colour checks for the two exterior tests."""
# ruff: noqa: INP001, PLR2004

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from sys import argv


@dataclass(frozen=True)
class Interval:
    """Closed rational interval."""

    lo: Q
    hi: Q

    def __add__(self, other: "Interval") -> "Interval":
        """Enclose a sum."""
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self) -> "Interval":
        """Reflect about zero."""
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other: "Interval") -> "Interval":
        """Enclose a difference."""
        return self + -other

    def __mul__(self, other: "Interval") -> "Interval":
        """Enclose a product."""
        terms = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return Interval(min(terms), max(terms))

    def sqrt(self) -> "Interval":
        """Enclose roots on the rational grid."""
        require(self.lo >= 0, "nonnegative radicand")
        grid = 10**15
        lo, hi = (isqrt(x.numerator * grid**2 // x.denominator) for x in (self.lo, self.hi))
        return Interval(Q(lo, grid), Q(hi + 1, grid))


def constant(x: int | Q) -> Interval:
    """Embed a rational."""
    return Interval(Q(x), Q(x))


def require(ok: bool, label: str) -> None:  # noqa: FBT001
    """Fail closed, including under optimization."""
    if not ok:
        raise SystemExit(label)


Vec = tuple[Interval, ...]
Edge = tuple[str, str]
Edges = set[Edge]
Points = dict[str, Vec]


def basis(i: int) -> Vec:
    """Return a standard basis vector."""
    return tuple(constant(int(j == i)) for j in range(5))


def add(*xs: Vec) -> Vec:
    """Add coordinatewise."""
    return tuple(sum(col, constant(0)) for col in zip(*xs, strict=True))


def scale(a: Interval, x: Vec) -> Vec:
    """Scale coordinatewise."""
    return tuple(a * v for v in x)


def dot(x: Vec, y: Vec) -> Interval:
    """Dot product."""
    return sum((a * b for a, b in zip(x, y, strict=True)), constant(0))


def edge(x: str, y: str) -> Edge:
    """Unordered pair in canonical order."""
    return (x, y) if x < y else (y, x)


ONE, HALF = constant(1), constant(Q(1, 2))
R = constant(Q(3, 4)).sqrt()
P = constant(Q(25, 48)).sqrt()
D = constant(Q(1, 12)).sqrt()
EPS = Q(1, 65536)
CUT = Q(2, 5) - Q(1, 20480)
ABC = frozenset(range(3))
RESERVES = frozenset(range(3, 6))
ALL = ABC | RESERVES
A0, A1, A2, B0, B1, B2 = range(6)
SIGNS = (1, -1)
H, N, E, F, T = (basis(i) for i in range(5))
CONTACTS = (H, add(scale(-HALF, H), scale(R, N)), add(scale(-HALF, H), scale(-R, N)))


def start() -> tuple[Points, Edges]:
    """Contacts and the antipodal low edge."""
    points = {f"a{i}": a for i, a in enumerate(CONTACTS)}
    points.update({f"x{s}": scale(constant(s) * R, E) for s in SIGNS})
    return points, {*combinations(("a0", "a1", "a2"), 2), edge("x1", "x-1")}


def geometry(points: Points, exact: Edges, near: Edges) -> None:
    """Verify all pair classes; exact diameter edges use the paper's identities."""
    seen: Edges = set()
    for x, y in combinations(points, 2):
        diff = add(points[x], scale(constant(-1), points[y]))
        d2 = dot(diff, diff)
        pair = edge(x, y)
        seen.add(pair)
        require(d2.lo > 0, f"coincidence: {pair}")
        if pair in exact:
            require(3 - EPS <= d2.lo <= 3 <= d2.hi, f"diameter identity: {pair}")
        elif pair in near:
            require(3 - EPS <= d2.lo <= d2.hi < 3, f"near edge: {pair}")
        else:
            require(d2.hi < 3 - EPS, f"nonedge: {pair}")
    require(not (exact & near) and exact | near <= seen, "edge declarations")
    for name, point in points.items():
        n2 = Q(3, 4) if name.startswith("x") else Q(1)
        value = dot(point, point)
        require(value.lo <= n2 <= value.hi, f"norm identity: {name}")


def can_colour(graph: Edges, lists: dict[str, frozenset[int]]) -> bool:
    """Exhaustive smallest-list-first check."""
    if not lists:
        return True
    v = min(lists, key=lambda x: (len(lists[x]), x))
    rest = {x: colours for x, colours in lists.items() if x != v}
    return any(
        can_colour(
            graph,
            {x: colours - {c} if edge(x, v) in graph else colours for x, colours in rest.items()},
        )
        for c in lists[v]
    )


def valid_colours(graph: Edges, lists: dict[str, frozenset[int]], colours: dict[str, int]) -> bool:
    """Audit an explicit (possibly partial) colouring."""
    return all(colour in lists[v] for v, colour in colours.items()) and all(
        colours[u] != colours[v] for u, v in graph if u in colours and v in colours
    )


def rectangle() -> None:
    """Check the minimum-size matching rectangle before freezing."""
    points, far = start()
    exterior = {
        f"{role}{s}": add(scale(HALF, H), scale(constant(s) * R, v))
        for role, v in (("u", F), ("v", T))
        for s in SIGNS
    }
    points.update(exterior)
    far.update((edge("u1", "u-1"), edge("v1", "v-1")))
    for s, i, j in product(SIGNS, repeat=3):
        label = f"p{s},{i},{j}"
        points[label] = add(
            scale(constant(s) * P, E),
            scale(-HALF, H),
            scale(constant(-i) * D, F),
            scale(constant(-j) * D, T),
            scale(constant(Q(s, 4)), N),
        )
        far.update(edge(label, x) for x in ("a0", f"x{-s}", f"u{i}", f"v{j}", f"p{-s},{-i},{-j}"))
    geometry(points, far, set())
    require((len(points), len(far)) == (17, 42), "rectangle counts")
    for omit in exterior:
        available = {v: RESERVES for v in points if v != omit and not v.startswith("a")}
        require(not can_colour(far, available), f"rectangle minus {omit} still needs A")


def pressure() -> tuple[Points, Edges]:
    """Build the nine-site pressure core and its exact graph."""
    points, far = start()
    points.update(
        {"u": add(scale(HALF, T), scale(R, F)), "v": add(scale(HALF, T), scale(-R, F)), "t": T},
    )
    far.add(edge("u", "v"))
    b = constant(Q(7, 48)).sqrt()
    for target, j in (("u", 1), ("v", -1)):
        for s in SIGNS:
            label = f"p{target}{s}"
            points[label] = add(
                scale(constant(s) * P, E),
                scale(-HALF, T),
                scale(constant(-j) * D, F),
                scale(constant(j) * b, H),
            )
            far.update(edge(label, x) for x in (target, "t", f"x{-s}"))
    far.update((edge("pu1", "pv-1"), edge("pu-1", "pv1")))
    return points, far


def add_pins(points: Points, far: Edges) -> dict[str, int]:
    """Add the fifteen actual A deleters."""
    owners = {f"a{i}": i for i in ABC}
    h, k = constant(Q(1, 5)), constant(Q(499, 1000))
    ell = (ONE - constant(Q(25, 48)) - h * h - k * k).sqrt()
    for i, a in enumerate(CONTACTS):
        for s in SIGNS:
            target, label = f"x{s}", f"l{s},{i}"
            points[label] = add(
                scale(ell, a), scale(constant(-s) * P, E), scale(h, F), scale(-k, T),
            )
            owners[label] = i
            far.add(edge(label, target))
        for target in ("u", "v", "t"):
            label = f"z{target}{i}"
            points[label] = add(scale(R, a), scale(-HALF, points[target]))
            owners[label] = i
            far.add(edge(label, target))
        far.update(edge(f"zu{i}", f"zv{j}") for j in ABC - {i})
    return owners


def base_lists(points: Points, far: Edges, owners: dict[str, int]) -> dict[str, frozenset[int]]:
    """Check strict base-frame disposition and compute actual lists."""
    rays = (F, add(scale(-HALF, F), scale(R, E)), add(scale(-HALF, F), scale(-R, E)))
    for name, point in points.items():
        wl = tuple(dot(a, point) for a in CONTACTS)
        m = tuple(dot(f, point) for f in rays)
        z = -dot(T, point)
        lo = max(v.lo for v in wl) + z.lo - max(v.hi for v in m)
        hi = max(v.hi for v in wl) + z.hi - max(v.lo for v in m)
        if name in owners:
            i = owners[name]
            require(lo > CUT and all(wl[i].lo > wl[j].hi for j in ABC - {i}), f"fixed: {name}")
        else:
            require(hi < CUT and z.hi < Q(7, 10), f"residual: {name}")
            require(dot(point, point).lo > Q(73, 100) ** 2, f"central: {name}")
            w2 = point[0] * point[0] + point[1] * point[1]
            require(name.startswith("x") or z.hi < 0 or w2.lo > Q(3, 100) ** 2, f"patch: {name}")
    return {
        v: ALL - {label for p, label in owners.items() if edge(v, p) in far}
        for v in points
        if v not in owners
    }


def coupled(*, mutate: bool) -> None:
    """Retain all actual lists across both exterior edges."""
    points, far = pressure()
    core = {v for v in points if not v.startswith("a")}
    delta = constant(Q(1, 512 if mutate else 1024))
    q, d = P - delta, D - delta
    b = (constant(Q(3, 4)) - q * q - d * d).sqrt()
    points["w"] = add(scale(q, E), scale(-HALF, T), scale(-d, F), scale(b, H))
    far.add(edge("w", "t"))
    near = {edge("w", "pv-1")}
    owners = add_pins(points, far)
    geometry(points, far, near)
    require((len(points), len(far), len(near)) == (28, 41, 1), "coupled counts")
    graph = far | near
    lists = base_lists(points, graph, owners)
    require(
        all(lists[z] == RESERVES for z in ("x1", "x-1", "u", "v", "t")), "actual stripped sites",
    )
    require(all(lists[z] == ALL for z in ("pu1", "pu-1", "pv1", "pv-1", "w")), "actual spare A")
    require(not can_colour(graph, dict.fromkeys(core, RESERVES)), "critical core failure")
    for omit in core:
        require(
            can_colour(graph, dict.fromkeys(core - {omit}, RESERVES)),
            f"critical deletion: {omit}",
        )
    bad = {"pu1": B0, "pu-1": B0, "pv1": B1, "pv-1": B1, "u": B1, "v": B0, "t": B2, "w": B0}
    require(valid_colours(graph, lists, bad), "bad high choice is proper")
    low_lists = {
        v: lists[v] - {b for p, b in bad.items() if edge(v, p) in graph} for v in ("x1", "x-1")
    }
    require(
        all(q == {B2} for q in low_lists.values()) and not can_colour(graph, low_lists),
        "low conflict",
    )
    good = {
        "x1": B0,
        "x-1": B1,
        "pu1": A1,
        "pu-1": B1,
        "pv1": B2,
        "pv-1": B2,
        "u": B2,
        "v": B1,
        "t": B0,
        "w": B1,
    }
    require(set(good) == set(lists) and valid_colours(graph, lists, good), "varying high repair")


def thresholds() -> None:
    """Check the strict projection and common-cap margins."""
    f, triangle = Q("1.00001"), Q(".00677")
    require(f * f > 1 + EPS and triangle * triangle > 3 * EPS, "sum bounds")
    require(3 * Q(".67") > 2 * f + triangle, "mixed endpoints cannot share pressure")
    gamma, beta = Q(".72"), Q(".17")
    require(3 * gamma**2 < (Q(5, 4) - EPS)**2, "antipodal low projection")
    require((1 - gamma**2) * (Q(".7")**2 + beta**2) < ((1 - EPS) / 2)**2, "common cap")


def main() -> None:
    """Replay both constructions."""
    require(argv[1:] in ([], ["--mutate"]), "usage: replay.py [--mutate]")
    thresholds()
    rectangle()
    coupled(mutate=bool(argv[1:]))
    print("OK: 17-point rectangle; 28-point actual lists; proper high repair")  # noqa: T201


if __name__ == "__main__":
    main()
