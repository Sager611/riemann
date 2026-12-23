# pyright: strict
"""Rational interval replay; equalities marked by the identities in REVIEW_REQUEST.md."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, other: "Interval") -> "Interval":
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other: "Interval") -> "Interval":
        return self + -other

    def __mul__(self, other: "Interval") -> "Interval":
        values = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return Interval(min(values), max(values))

    def contains(self, value: int | Q) -> bool:
        return self.lo <= value <= self.hi


def r(n: int, d: int = 1) -> Interval:
    q = Q(n, d)
    return Interval(q, q)


def sqrt(x: Interval) -> Interval:
    require(x.lo >= 0, "nonnegative radicand")
    scale = 10**32
    lo = isqrt(x.lo.numerator * scale**2 // x.lo.denominator)
    hi = isqrt(x.hi.numerator * scale**2 // x.hi.denominator)
    return Interval(Q(lo, scale), Q(hi + 1, scale))


type Vec = tuple[Interval, Interval, Interval, Interval, Interval]
type Edge = frozenset[str]


def plus(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4] + b[4])


def scale(c: Interval, a: Vec) -> Vec:
    return (c * a[0], c * a[1], c * a[2], c * a[3], c * a[4])


def sub(a: Vec, b: Vec) -> Vec:
    return plus(a, scale(r(-1), b))


def dot(a: Vec, b: Vec) -> Interval:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4]


def norm2(a: Vec) -> Interval:
    return dot(a, a)


def d2(a: Vec, b: Vec) -> Interval:
    return norm2(sub(a, b))


def edge(a: str, b: str) -> Edge:
    return frozenset((a, b))


def rounded_up(x: Q) -> Q:
    return Q(-(-x.numerator * 10**12 // x.denominator), 10**12)


ZERO, ONE = r(0), r(1)
s3 = sqrt(r(3))
t3 = r(1, 2) * s3
e: Vec = (ZERO, ZERO, ZERO, ZERO, ONE)
k: Vec = (ZERO, ONE, ZERO, ZERO, ZERO)
ell: Vec = (ZERO, ZERO, ZERO, ONE, ZERO)
a_tri: tuple[Vec, ...] = ((ONE, ZERO, ZERO, ZERO, ZERO), (r(-1, 2), t3, ZERO, ZERO, ZERO),
                          (r(-1, 2), -t3, ZERO, ZERO, ZERO))
u_tri: tuple[Vec, ...] = ((ZERO, ZERO, ONE, ZERO, ZERO), (ZERO, ZERO, r(-1, 2), t3, ZERO),
                          (ZERO, ZERO, r(-1, 2), -t3, ZERO))
m = tuple(scale(t3, u) for u in u_tri)
z = tuple(plus(scale(-sqrt(r(1, 3)), u), scale(sqrt(r(2, 3)), (ZERO, ZERO, -u[3], u[2], ZERO)))
          for u in u_tri)
S: dict[str, Vec] = {f"a{i}": a for i, a in enumerate(a_tri)}
S.update({f"g{j}{i}": plus(scale(r(-1, 2), a_tri[i]), m[j])
          for j, i in product(range(3), repeat=2)})
S.update({f"z{j}": v for j, v in enumerate(z)})
core_color = {f"a{i}": i for i in range(3)} | {f"z{j}": 3 + (j + 1) % 3 for j in range(3)}
core_color |= {f"g{j}{i}": 3 + j for j, i in product(range(3), repeat=2)}
core_edges = (
    {edge(f"a{i}", f"a{j}") for i, j in combinations(range(3), 2)}
    | {edge(f"z{i}", f"z{j}") for i, j in combinations(range(3), 2)}
    | {edge(f"a{i}", f"g{j}{i}") for j, i in product(range(3), repeat=2)}
    | {edge(f"z{j}", f"g{j}{i}") for j, i in product(range(3), repeat=2)}
    | {edge(f"g{j}{i}", f"g{s}{t}") for (j, i), (s, t) in
       combinations(product(range(3), repeat=2), 2) if j != s and i != t}
)


def check_graph(pts: dict[str, Vec], exact: set[Edge], unit: set[str]) -> dict[Edge, Interval]:
    for name, point in pts.items():
        n2 = norm2(point)
        require(n2.contains(1) if name in unit else n2.hi < 1, f"unit ball: {name}")
    ds: dict[Edge, Interval] = {}
    for p, q in combinations(pts, 2):
        pq, square = edge(p, q), d2(pts[p], pts[q])
        require(0 < square.lo, f"distinct: {p}, {q}")
        require(square.contains(3) if pq in exact else square.hi < 3, f"edge: {p}, {q}")
        ds[pq] = square
    require(exact <= ds.keys(), "all predicted edges present")
    return ds


def mixed_path() -> None:
    lam = sqrt(r(48000000, 48217813))
    x0 = scale(lam * r(1069, 1000), plus(scale(r(1, 4), a_tri[0]), m[0]))
    y0 = scale(lam * r(32, 25), plus(scale(r(-1, 2), a_tri[0]), scale(r(-1, 2), m[0])))
    v = scale(sqrt(r(1, 3)), sub(x0, y0))
    h = r(1, 100000)
    h2 = h * h
    L = sqrt(r(3) - r(5) * h2)
    point = S.copy()
    point["y"] = plus(y0, scale(-h, e))
    mutable = ("xp", "xm", "y")
    for s, name in ((1, "xp"), (-1, "xm")):
        point[name] = plus(plus(plus(y0, scale(L, v)), scale(r(s) * h, k)), scale(h, e))

    frozen = core_color.copy()
    east, west = {"xp", "xm"}, {"y"}
    exact = core_edges | {edge("y", "xp"), edge("y", "xm")}

    def protect_y(name: str, color: int, c: Interval, kshift: int, blocked: tuple[str, ...]) -> None:
        w2 = r(2 if kshift == 0 else 5) + c * c
        M = sqrt(r(3) - w2 * h2)
        point[name] = plus(plus(plus(y0, scale(L - M, v)), scale(r(kshift) * h, k)),
                           scale(c * h, ell))
        frozen[name] = color
        west.add(name)
        exact.update(edge(name, x) for x in blocked)

    for label in range(2, 6):
        c = r(18 + label, 10)
        protect_y(f"u{label}", label, c, 0, ("xp", "xm"))
        name = f"w{label}"
        N = sqrt(r(3) - (ONE + c * c) * h2)
        point[name] = plus(plus(y0, scale(N, v)), scale(c * h, ell))
        frozen[name] = label
        east.add(name)
        exact.add(edge(name, "y"))
    protect_y("up", 1, r(2), -1, ("xp",))
    protect_y("um", 0, r(2), 1, ("xm",))

    ds = check_graph(point, exact, set(S))
    for name in mutable:
        x = point[name]
        alpha = ONE - norm2(x)
        require(norm2(x).lo > Q(4, 9), f"not small-ball: {name}")
        require(all(d2(x, a).lo > Q(1, 100) for a in a_tri), f"not collar: {name}")
        b = (x[0], x[1], x[2], x[3], ZERO)
        require(dot(b, z[0] if name != "y" else a_tri[0]).hi < Q(-51, 100), f"not halo: {name}")
        require((r(2) * h2).hi < (alpha * alpha).lo, f"below height guard: {name}")
        require(all((dot(b, a) * r(3) - (ONE + alpha)).hi < 0 for a in a_tri),
                f"below score guard: {name}")
    require(all(point[name][4].contains(0) for name in (east | west) - set(mutable)), "slab")
    require(all(not e0 <= frozen.keys() or len({frozen[n] for n in e0}) == 2 for e0 in exact),
            "legal boundary")
    menus = {x: set(range(6)) - {color for n, color in frozen.items() if edge(x, n) in exact}
             for x in mutable}
    require(tuple(menus[x] for x in mutable) == ({0}, {1}, {0, 1}), "expected menus")
    require(all(any(c != d for c, d in product(menus[x], menus[y]))
                for x, y in combinations(mutable, 2) if edge(x, y) in exact), "edgewise")
    same_frozen = sum(c0 != cy and c1 != cy
                      for c0, c1, cy in product(menus["xp"], menus["xm"], menus["y"]))
    require(same_frozen == 0, "frozen joint path")
    repaired = core_color | dict.fromkeys(east, 3) | dict.fromkeys(west, 4)
    require(frozen.keys() | set(mutable) == repaired.keys(), "same input after reselection")
    require(all(len({repaired[n] for n in e0}) == 2 for e0 in exact), "unfrozen coloring")
    repaired_bound = max(ds[edge(p, q)].hi for p, q in combinations(point, 2)
                         if repaired[p] == repaired[q])
    require(repaired_bound < Q(2999, 1000), "unfrozen strict cutoff")
    nonedge_cap = rounded_up(max(ds[d].hi for d in ds.keys() - exact))
    require(nonedge_cap < 3, "strict frozen diagnostic threshold")
    print(f"mixed path: {len(point)} sites, {len(ds)} distances, {len(exact)} exact edges")
    print(f"all nonedges <= {nonedge_cap}; menus {tuple(sorted(menus[x]) for x in mutable)};"
          f" each edge feasible; {same_frozen} joint choices")
    print(f"unfrozen two-cluster reselection (core unchanged): squared cutoff {rounded_up(repaired_bound)}")
    for name in mutable:
        print(f"  {name} frozen exact neighbors: " +
              " ".join(f"{n}:{frozen[n]}" for n in frozen if edge(name, n) in exact))


def aperture_controls() -> None:
    pins = {f"a{i}": a for i, a in enumerate(a_tri)}
    contact_edges = {edge(f"a{i}", f"a{j}") for i, j in combinations(range(3), 2)}

    x = scale(r(-1), e)
    y = plus(scale(t3, u_tri[0]), scale(r(1, 2), e))
    w = scale(r(-1), plus(x, y))
    tri = pins | {"x": x, "y": y, "w": w}
    check_graph(tri, contact_edges | {edge(p, q) for p, q in combinations(("x", "y", "w"), 2)},
                set(tri))

    inv_sqrt2 = sqrt(r(1, 2))
    x = scale(inv_sqrt2, plus(e, u_tri[0]))
    u = scale(inv_sqrt2, sub(e, u_tri[0]))
    y = scale(inv_sqrt2, sub(ell, e))
    v = scale(-inv_sqrt2, plus(ell, e))
    c_four = pins | {"x": x, "u": u, "y": y, "v": v}
    check_graph(c_four, contact_edges | {edge(p, q) for p, q in product(("x", "u"), ("y", "v"))},
                set(c_four))

    for name, sites, X, Y, G, E in (
        ("two triangles", tri, ("y", "w"), ("x", "w"), Q(3, 4), Q(1, 4)),
        ("cross-active C4", c_four, ("y", "v"), ("x", "u"), Q(0), Q(1)),
    ):
        x, y = sites["x"], sites["y"]
        cx = scale(r(1, 2), plus(sites[X[0]], sites[X[1]]))
        cy = scale(r(1, 2), plus(sites[Y[0]], sites[Y[1]]))
        nx, ny = sub(x, cx), sub(y, cy)
        require(all(dot(n, sub(sites[p], c)).contains(0)
                    for n, c, ns in ((nx, cx, X), (ny, cy, Y)) for p in ns), "projection")
        gamma = r(3) - r(1, 4) * sum_i(d2(sites[p], sites[q]) for p, q in product(X, Y))
        E0 = norm2(plus(plus(x, y), plus(cx, cy)))
        require(gamma.contains(G) and E0.contains(E), "aperture control identities")
        cone = dot(nx, ny) + r(99, 140) * sqrt(norm2(nx) * norm2(ny))
        require(cone.lo > 0 if G else cone.hi < 0, "normal alignment control")
        print(f"{name}: Gamma={G}, E={E}, alignment {'possible' if G else 'excluded'}")


def sum_i(values: Iterable[Interval]) -> Interval:
    result = ZERO
    for value in values:
        result += value
    return result


if __name__ == "__main__":
    mixed_path()
    aperture_controls()
