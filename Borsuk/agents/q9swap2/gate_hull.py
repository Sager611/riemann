"""Exact verifier for the two-partition gate hull and its strict-label rays."""

# ruff: noqa: INP001, T201

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv
from typing import Literal, NamedTuple, TypeAlias

RESERVE = 8
BASE = range(RESERVE)
SITE_COUNT, RAY_COUNT = 28, 56
NEUTRAL = frozenset(range(4, 8))
PARTITIONS = (
    (frozenset({4, 5}), frozenset({6, 7})),
    (frozenset({4, 6}), frozenset({5, 7})),
)
G0 = (frozenset({0, 1}), frozenset({2, 3}))
G1 = (frozenset({0, 2}), frozenset({1, 3}))
C = Q(12, 37)
B = Q(35, 74)
RAD = Q(3, 4) * (1 - C * C) - C / 2
MIN_D2 = Q(1, 100)
MAX_NONUNIT = Q(999, 1000)
T2 = Q(9999999, 10000000)
RAY = Q(1, 10**9)
Pair: TypeAlias = tuple[int, int]
Field: TypeAlias = tuple[Q, Q]


class Point(NamedTuple):
    """A barycentric vector and height a+b sqrt(RAD)."""

    mu: tuple[Q, ...]
    height: Field

    @property
    def high(self) -> frozenset[int]:
        """Nearest-anchor palette."""
        return frozenset(j for j in BASE if self.mu[j] == max(self.mu))

    @property
    def label(self) -> int:
        """Least-label tie break."""
        return min(self.high)


class Site(NamedTuple):
    """Point with exact prototype role; wing is the layer wing of its group."""

    x: Point
    kind: Literal["anchor", "gate", "layer"]
    wing: int
    group: frozenset[int]
    neutral: frozenset[int]


def require(condition: bool, message: str) -> None:  # noqa: FBT001
    """Check under both regular and optimized Python."""
    if not condition:
        raise ValueError(message)


def sign(a: Q, b: Q = Q(0)) -> int:
    """Exact sign of a+b sqrt(RAD)."""
    sa, sb = int(a > 0) - int(a < 0), int(b > 0) - int(b < 0)
    if sa * sb >= 0:
        return sa or sb
    d = a * a - RAD * b * b
    return sa * (int(d > 0) - int(d < 0))


def distance(x: Point, y: Point) -> Field:
    """Squared distance in the original dimension-eight geometry."""
    a, b = x.height[0] - y.height[0], x.height[1] - y.height[1]
    differences = (p - q for p, q in zip(x.mu, y.mu, strict=True))
    planar = sum((d * d for d in differences), Q(0)) / 2
    return planar + a * a + RAD * b * b, 2 * a * b


def dist_cmp(x: Point, y: Point, bound: Q) -> int:
    """Compare squared distance with the rational bound."""
    a, b = distance(x, y)
    return sign(a - bound, b)


def sites(*, mutate: bool = False) -> tuple[Site, ...]:
    """Eight anchors, sixteen layers and four gates."""
    out = [
        Site(
            Point(tuple(Q(i == j) for j in BASE), (Q(0), Q(0))),
            "anchor",
            0,
            frozenset({i}),
            frozenset(),
        )
        for i in BASE
    ]
    for wing, groups in ((1, G0), (-1, G1)):
        for low in groups:
            gate_mu = tuple(Q(1, 8) + C * (Q(1, 4) - int(i in low)) for i in BASE)
            height = -wing * B
            if mutate and len(out) == RESERVE:
                height += Q(1, 1000)
            out.append(Site(Point(gate_mu, (height, Q(0))), "gate", wing, low, NEUTRAL))
            for c in (c for partition in PARTITIONS for c in partition):
                mu = tuple(Q(3 if j in low | c else -1, 8) for j in BASE)
                out.append(Site(Point(mu, (-wing * B, Q(wing))), "layer", wing, low, c))
    return tuple(out)


def unit(x: Site, y: Site) -> bool:
    """Claimed unit-edge role types."""
    if "anchor" in (x.kind, y.kind):
        return x.kind == y.kind
    if x.kind == y.kind == "gate":
        return x.wing != y.wing
    if x.kind == y.kind == "layer":
        return x.wing == y.wing and not x.x.high & y.x.high
    return x.wing == y.wing and x.group == y.group


def ray(x: Point, j: int, t: Q) -> Point:
    """Move from a max-tied prototype toward v_j."""
    require(j in x.high and 0 < t < 1, "invalid ray")
    return Point(
        tuple((1 - t) * c + t * int(k == j) for k, c in enumerate(x.mu)),
        ((1 - t) * x.height[0], (1 - t) * x.height[1]),
    )


def proper(edges: set[Pair], colours: dict[int, int]) -> bool:
    """Test all edges of the coloured induced graph."""
    for i, j in edges:
        if i in colours and j in colours and colours[i] == colours[j]:
            return False
    return True


def own_or_reserve(
    points: tuple[Point, ...],
    edges: set[Pair],
    subset: tuple[int, ...],
) -> bool:
    """Exact exhaustive check for the unpaired case, recomputing activity."""
    old = {i: points[i].label for i in subset}
    active = sorted(
        {
            v
            for i, j in combinations(subset, 2)
            if (i, j) in edges and old[i] == old[j]
            for v in (i, j)
        },
    )
    for row in product((False, True), repeat=len(active)):
        col = old | {
            i: RESERVE for i, reserve in zip(active, row, strict=True) if reserve
        }
        if proper(edges, col):
            return True
    return False


def check_geometry(data: tuple[Site, ...]) -> None:
    """Exact diameter-one body, gap, anchor sites and residual."""
    require(
        RAD > 0 and sign(-B - Q(1, 5), Q(1)) > 0 and sign(-B - Q(49, 200), Q(1)) < 0,
        "invalid layer height",
    )
    require(Q(47, 100) < B < Q(1, 2) and 4 * B * B + C * C == 1, "invalid gate ellipse")
    require(len(data) == len(set(data)) == SITE_COUNT, "bad prototype count")
    require(
        all(sum(p.x.mu) == 1 and len(p.x.mu) == RESERVE for p in data),
        "bad projections",
    )
    for a, b in combinations(data, 2):
        require(dist_cmp(a.x, b.x, MIN_D2) >= 0, "separation too small")
        if unit(a, b):
            require(
                dist_cmp(a.x, b.x, Q(1)) == 0,
                f"missing contact: {a.kind}/{b.kind}",
            )
        else:
            require(
                dist_cmp(a.x, b.x, MAX_NONUNIT) <= 0,
                f"nonunit gap too small: {(a.kind, a.wing, a.group, a.neutral)}, "
                f"{(b.kind, b.wing, b.group, b.neutral)} d²={distance(a.x, b.x)}",
            )
    for wing in (-1, 1):
        require(
            any(
                p.wing == wing and p.kind == "layer" and min(p.x.mu) == Q(-1, 8)
                for p in data
            ),
            "missing residual witness",
        )


def check_rays(data: tuple[Site, ...]) -> None:
    """Check a single 56-point ray sample, every base pair and minimal subcores."""
    origin: list[int] = list(BASE)
    points: list[Point] = [data[i].x for i in BASE]
    slots: dict[tuple[int, int, frozenset[int], frozenset[int]], int] = {}
    for i, p in enumerate(data[RESERVE:], start=RESERVE):
        for j in sorted(p.neutral):
            slots[
                (p.wing, j, p.group, frozenset() if p.kind == "gate" else p.neutral)
            ] = len(points)
            points.append(ray(p.x, j, RAY))
            origin.append(i)
            require(points[-1].high == {j}, "not a strict label")
    pts = tuple(points)
    require(len(pts) == len(set(pts)) == RAY_COUNT, "bad ray count")
    edges: set[Pair] = set()
    for i, j in combinations(range(len(pts)), 2):
        edge = origin[i] != origin[j] and unit(data[origin[i]], data[origin[j]])
        require(dist_cmp(pts[i], pts[j], Q(1)) <= 0, "inadmissible ray")
        require((dist_cmp(pts[i], pts[j], T2) > 0) == edge, "threshold graph changed")
        if edge:
            edges.add((i, j))
    active = {v for i, j in edges if pts[i].label == pts[j].label for v in (i, j)}
    require(active == set(range(RESERVE, len(pts))), "wrong active set")
    repaired = {i: i for i in BASE}
    for i in active:
        p = data[origin[i]]
        repaired[i] = (
            min(p.group)
            if p.kind == "layer"
            else (RESERVE if p.wing == -1 else pts[i].label)
        )
    require(proper(edges, repaired), "no frozen repair")
    for a, b in combinations(BASE, 2):
        pair = {a, b}
        part = next(part for part in PARTITIONS if pair not in part)
        selected = list(BASE)
        for wing, groups in ((1, G0), (-1, G1)):
            for low, c in zip(groups, part, strict=True):
                j = min(c - pair)
                selected.extend(
                    (slots[(wing, j, low, c)], slots[(wing, j, low, frozenset())]),
                )
        sub = tuple(sorted(selected))
        require(
            all(pts[i].label not in pair for i in sub[RESERVE:]),
            "paired core label",
        )
        require(not own_or_reserve(pts, edges, sub), "reserve found on obstruction")
        require(
            all(
                own_or_reserve(pts, edges, tuple(i for i in sub if i != r))
                for r in sub[RESERVE:]
            ),
            "fixed-pair core not minimal",
        )
    print(
        f"{len(pts)} strict-ray points, {len(edges)} far edges; "
        "28 deletion-minimal fixed-pair cores; frozen repair passes",
    )


def main() -> None:
    """Verify, or reject one deliberately broken contact."""
    require(argv[1:] in ([], ["--mutate"]), "unknown argument")
    data = sites(mutate=bool(argv[1:]))
    check_geometry(data)
    check_rays(data)
    print("Compact hull bounds: minimum d² ≥ 1/100; nonunit d² ≤ 999/1000")


if __name__ == "__main__":
    main()
