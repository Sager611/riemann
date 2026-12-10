"""Exact replay of circle-compatible opposite-axis loan failures and repairs."""

# Standalone certificate: literal constants match the proof; print replay results.
# ruff: noqa: D103, FBT001, INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, pairwise, permutations, product
from math import isqrt

type Vec = tuple[Q, ...]
H = tuple(tuple(map(Q, h)) for h in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
FORK = (
    (183451, 183451, -182330, -243704, -244459, 121201),
    (102214, 102214, 353553, 282499, 283619, -258106),
    (-119665, -118545, -215632, -246959, 288644, 287524),
    (-560, 452722, -560, 102392, -237609, -175318),
)
PREFIX = (
    (173343, 145277, -121760, -281716, -275815, -204948),
    (26175, 26175, 404235, 215324, 227554, 227554),
    (-6115, 6115, -445779, -254691, 7026, 147021),
    (-139272, 139272, 127042, 487512, 1165, -145408),
    (328872, -322335, -297654, -120668, 132898, -132898),
)
CHAIN = (
    (152616, 152616, -152540, -291440, -291440, -247846),
    (38, 38, 468106, 157798, 157798, 157874),
    (13237, 13161, -426827, -144823, -144865, 282629),
    (90908, -270896, 90832, 263338, 263414, -275959),
    (-43872, 353553, -43872, -199076, 321260, 321184),
    (-194726, -194650, -194726, 104353, -208849, -208792),
)

type Edges = frozenset[tuple[int, int]]
type Branch = tuple[int, int, int]


def require(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(message)


def plus(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(t: Q, a: Vec) -> Vec:
    return tuple(t * x for x in a)


def diff(a: Vec, b: Vec) -> Vec:
    return plus(a, scale(Q(-1), b))


def dot(a: Vec, b: Vec) -> Q:
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def sq(a: Vec) -> Q:
    return dot(a, a)


def cross(a: Vec, b: Vec) -> Vec:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def best(a: Vec, sites: tuple[Vec, ...]) -> tuple[int, ...]:
    scores = tuple(dot(a, s) for s in sites)
    return tuple(i for i, s in enumerate(scores) if s == max(scores))


def align(roll: int) -> tuple[Vec, ...]:
    sites = tuple(scale(Q(-1), h) for h in H)
    if roll == 0:
        return sites
    require(abs(roll) == 60, "unsupported roll")
    return tuple(
        scale(
            Q(1, 2),
            plus(
                plus(v, scale(Q(roll, 60), cross(H[0], v))),
                scale(dot(v, H[0]) / 3, H[0]),
            ),
        )
        for v in sites
    )


def root_bounds(a: int, b: int) -> tuple[Q, Q]:
    d = 10**12
    n = isqrt(d * d * a // b)
    lo, hi = Q(n, d), Q(n + 1, d)
    require(lo**2 <= Q(a, b) < hi**2, "invalid root enclosure")
    return lo, hi


def stereo(d: Vec) -> Vec:
    t = scale(1 / (1 + d[-1]), d[:-1])
    p = sq(t)
    return scale(1 / (1 + p), (*scale(Q(2), t), 1 - p))


def verify_extension(points: tuple[Vec, ...], edges: Edges) -> None:
    one_over_root2 = root_bounds(1, 2)
    lens_z = tuple(Q(201, 1000) - v / 50 for v in root_bounds(519, 1))
    center = scale(Q(3, 100), H[0]) + scale(Q(201, 1000), H[0])
    for i, p in enumerate(points):
        w, b = p[:3], p[3:]
        require(sq(p) < Q(3, 8) and sq(b) > Q(5, 32) ** 2, f"norm or height at {i}")
        for j, h in enumerate(H):
            require(
                all(sq(p) + Q(3, 8) - c * dot(w, h) < 1 for c in one_over_root2),
                f"contact {i}/{j}",
            )
        tangent = plus(b, scale(Q(1, 7), w))
        perp = diff(tangent, scale(dot(tangent, H[0]) / 3, H[0]))
        spare = Q(3, 4) - sq(diff(p, center))
        require(spare > 0 and spare**2 > Q(49, 50) * sq(perp), f"full circle at {i}")
        for v0 in set(permutations((9, 9, -18))):
            v = tuple(Q(u, 500) for u in v0)
            for z in lens_z:
                lens = diff(scale(Q(13, 100), H[0]), scale(Q(7), v)) + plus(
                    scale(z, H[0]), v
                )
                require(sq(diff(p, lens)) < 1, f"lens at {i}")
    for i, j in combinations(range(len(points)), 2):
        d2 = sq(diff(points[i], points[j]))
        if (i, j) in edges:
            require(d2 == 1, f"missing unit edge {i}-{j}")
        else:
            require(d2 < 1, f"not strictly short {i}-{j}")


def make_chain(rows: tuple[tuple[int, ...], ...], *, shorten: bool) -> tuple[Vec, ...]:
    seeds = tuple(tuple(Q(v, 10**6) for v in row) for row in rows)
    points = [seeds[0]]
    require(all(len(row) == 6 for row in rows), "not six-dimensional")
    for i, (p, q) in enumerate(pairwise(seeds), start=2):
        d = stereo(diff(q, p))
        points.append(
            plus(
                points[-1],
                scale(Q(99999, 100000) if shorten and i == len(rows) else Q(1), d),
            )
        )
    return tuple(points)


def branches(points: tuple[Vec, ...], roll: int) -> tuple[Branch, ...]:
    sites = align(roll)
    require(
        all(sq(f) == 3 for f in sites)
        and all(dot(f, g) == -1 for f, g in combinations(sites, 2)),
        "not a tetrahedral frame",
    )
    return tuple(
        (i, j, k)
        for i, p in enumerate(points)
        for j in best(p[:3], H)
        for k in best(p[3:], sites)
    )


def covers(copies: tuple[Branch, ...], edges: Edges) -> tuple[tuple[int, ...], ...]:
    return tuple(
        colors
        for colors in product(*[(j,) if k == 0 else (j, 3 + k) for _, j, k in copies])
        if all(
            colors[i] != colors[j] or tuple(sorted((a, b))) not in edges
            for i, (a, _, _) in enumerate(copies)
            for j, (b, _, _) in enumerate(copies[:i])
        )
    )


def check_chain(
    rows: tuple[tuple[int, ...], ...],
    contacts: tuple[int, ...],
    cones: tuple[int, ...],
    roll: int,
    *,
    shorten: bool = False,
) -> None:
    points = make_chain(rows, shorten=shorten)
    edges = frozenset((i, i + 1) for i in range(len(points) - 1))
    verify_extension(points, edges)
    bad = branches(points, roll)
    require(
        bad == tuple(zip(range(len(points)), contacts, cones, strict=True)),
        f"wrong strict lists: {bad}",
    )
    if roll == 0:
        require(
            covers(bad, edges) == ((0, 4, 2, 6, 1),), "prefix is not uniquely forced"
        )
        print("Exact four-edge canonical prefix; unique cover (0,4,2,6,1)")
        return
    require(not covers(bad, edges), "failure has a cover")
    repairs = tuple(covers(bad[:i] + bad[i + 1 :], edges) for i in range(len(bad)))
    require(all(repairs), "failure is not deletion-minimal")
    good = branches(points, 0)
    assignment = covers(good, edges)
    require(bool(assignment), "no canonical-roll repair")
    print(
        f"Exact {len(points)}-site failure at {roll}°; "
        f"canonical roll {good}, repair {assignment[0]}",
    )
    print("Deletion repairs:", tuple(c[0] for c in repairs))


def check_estimates(*, mutate: bool) -> None:
    a2, kap2, ell, sigma, big_r = (
        Q(".121203"),
        Q(".0308"),
        Q(".251097"),
        Q(".9899"),
        Q(".613"),
    )
    alo, ahi, k_hi = Q(".34814"), Q(".34815"), Q(".1755")
    require(
        alo**2 < a2 < ahi**2
        and k_hi**2 > kap2
        and sigma**2 < Q(".98") < Q(".99") ** 2
        and big_r**2 > Q(3, 8),
        "bad majorants",
    )
    shift = Q("1.012")
    require(
        Q(".363") * sigma > ell + k_hi * big_r
        and Q(".705") * sigma > 2 * ahi
        and Q(".702") * Q(".99") < 2 * alo
        and sigma * shift > 1
        and 2 * ahi * Q(".354") < ell
        and (sigma * Q(".51") - ell) > 0
        and (sigma * Q(".51") - ell) ** 2 > (4 * a2 + kap2) * (Q(3, 8) - Q(".51") ** 2),
        "bad width bounds",
    )
    require(
        (2 * big_r - Q(".27")) * shift < 1
        and 2 * (Q(".363") + shift / 8) * shift < 1
        and 3 * Q(".354") ** 2 > Q(3, 8)
        and 3 * Q(".254") ** 2 > Q(".439") ** 2
        and 12 * Q(".13") ** 2 < Q(".451") ** 2
        and Q(3, 8) - Q(".55") ** 2 < Q(".27") ** 2
        and Q(".55") ** 2 + Q(".341448") + Q(".878") * Q(".55") - Q(".451") * Q(".27")
        > 1,
        "bad defect or longitude cut",
    )
    s, c = Q(".25"), Q(".27")
    r0 = Q(".363") + Q(".705") * Q(".11")
    # Endpoints in the piecewise-convex envelope of §2.
    bounds = [
        s**2 + c**2 + max(Q(0), r0**2 - c * r0),
        Q(".14") ** 2 + c**2 + Q(".51") ** 2 - c * Q(".51"),
        Q(".30") ** 2 + c**2,
    ]
    for q, root_lo in ((Q(".39"), Q(".47")), (Q(".55"), Q(".26"))):
        require(root_lo**2 < Q(3, 8) - q * q, "bad square-root endpoint")
        bounds.append(Q(3, 8) - 2 * s * q + s * s + c * c - c * root_lo)
    bounds.append(Q(".35") ** 2 + c * c)
    for v in (Q(0), Q(".1")):
        r = Q(".363") - Q(".702") * v
        bounds.append((v + s) ** 2 + r * r - c * r + c * c)
    for v in (Q(".1"), Q(".354")):
        r = Q(".363") - Q(".702") * v
        bounds.append((v + s) ** 2 + r * r - 2 * c * Q("1.414") * v + c * c)
    require(
        Q("1.414") ** 2 < 2
        and max(bounds) < Q(".214" if mutate else ".215")
        and 3 * Q(".215") < Q(2, 3),
        "bad translated cap",
    )
    print("Exact transverse-cap bounds for one-branch triangles")


def main() -> None:
    p = ArgumentParser()
    p.add_argument("--mutate", action="store_true")
    p.add_argument("--mutate-cap", action="store_true")
    args = p.parse_args()
    check_estimates(mutate=args.mutate_cap)
    check_chain(FORK, (0, 0, 2, 2), (0, 1, 1, 0), -60)
    check_chain(PREFIX, (0, 0, 2, 2, 1), (0, 1, 1, 3, 3), 0)
    check_chain(CHAIN, (0, 0, 1, 1, 2, 2), (0, 1, 1, 3, 3, 0), 60, shorten=args.mutate)


if __name__ == "__main__":
    main()
