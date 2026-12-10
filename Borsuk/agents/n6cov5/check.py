"""Exact geometry and branch-list checks for the circle extension."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product

type Vec = tuple[Q, ...]
type ListPair = tuple[int, ...]

H: tuple[Vec, ...] = tuple(
    tuple(map(Q, t)) for t in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
)
R2, CUT = Q(3, 8), Q(5, 32)
ALPHA, HEIGHT, K = Q(3, 100), Q(201, 1000), Q(1, 7)
GAMMA = Q(13, 100)
LENS = tuple(
    tuple(Q(i, 500) for i in t) for t in sorted(set(permutations((9, 9, -18))))
)


def require(ok: bool, message: str) -> None:  # noqa: FBT001 (assertion predicate)
    if not ok:
        raise SystemExit(message)


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(x: Q, a: Vec) -> Vec:
    return tuple(x * y for y in a)


def sub(a: Vec, b: Vec) -> Vec:
    return add(a, scale(Q(-1), b))


def dot(a: Vec, b: Vec) -> Q:
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def norm2(a: Vec) -> Q:
    return dot(a, a)


def diff2(a: Vec, b: Vec) -> Q:
    return norm2(sub(a, b))


def perp(a: Vec) -> Vec:
    return sub(a, scale(sum(a, Q(0)) / 3, H[0]))


def unit(d: Vec) -> Vec:
    # Rational stereographic normalization of a *seed* direction; no radicals.
    t = scale(1 / (1 + d[-1]), d[:-1])
    tt = norm2(t)
    return (*scale(2 / (1 + tt), t), (1 - tt) / (1 + tt))


def seed(*v: int) -> Vec:
    return tuple(Q(i, 1000) for i in v)


def points(*, mutate: bool) -> tuple[Vec, ...]:
    x = seed(33, 16, -392, -144, -127, 298)
    y0 = seed(15, 15, 354, 21, 463, 37)
    a0 = seed(138, -138, 122, 319, 306, -249)
    b0 = seed(152, 152, -136, -281, -281, -240)
    y = add(x, unit(sub(y0, x)))
    a = add(x, scale(Q(999, 1000) if mutate else Q(1), unit(sub(a0, x))))
    b = add(y, unit(sub(b0, y0)))
    return x, y, a, b


def maximum(x: Vec, sites: tuple[Vec, ...]) -> int:
    vals = tuple(dot(x, a) for a in sites)
    require(vals.count(max(vals)) == 1, "unexpected tie")
    return vals.index(max(vals))


def fits(
    lists: tuple[ListPair, ...], edges: set[tuple[int, int]], colours: tuple[int, ...]
) -> bool:
    return all(c in ls for c, ls in zip(colours, lists, strict=True)) and all(
        colours[i] != colours[j] for i, j in edges
    )


def check_constants() -> None:
    w02, a2 = 3 * ALPHA**2, 3 * HEIGHT**2
    offset = Q(3, 4) - R2 - w02 - a2
    # The nonpositive-hemisphere bound needs a <= the transverse radius.
    require(Q(1, 9) < a2 < Q(49, 200), "circle hemisphere radius")
    t0 = w02 + a2
    require(Q(7, 20) ** 2 < t0 < Q(9, 25) ** 2, "circle centre")
    require(8 * offset**2 + 2 * t0 < 1, "tight-frame incompatibility")
    # Whole translated/rotated near-anchor pair, even with eta perturbation.
    eta = Q(1, 200)
    require(
        Q(5, 8) ** 2 > R2 and 2 * Q(5, 8) * eta + eta**2 < Q(2, 25) ** 2,
        "near-anchor translation",
    )
    tlo, thi = Q(27, 100) ** 2, Q(44, 100) ** 2
    f = (1 + eta) ** 2 - Q(1, 4) - R2
    require(
        thi < f - Q(1, 8) and 8 * (f - tlo) ** 2 + 2 * tlo < 1,
        "near-anchor incompatibility",
    )
    # No purely transverse point of height >= .61 fits the full module.
    hb, qb, ab, zmin = Q(61, 100), Q(17, 50), Q(349, 1000), Q(254, 1000)
    lb = Q(3, 4) - hb**2 - t0
    require(
        ab**2 > a2 and Q(1, 9) < a2 < Q(49, 200) and 2 * hb / 3 > lb,
        "thin transverse hemisphere",
    )
    require(
        Q(49, 50) * (hb**2 - qb**2) > (lb + 2 * ab * qb) ** 2, "thin transverse tube"
    )
    rh = 3 * (GAMMA**2 + zmin**2) + (1 + 1 / K**2) * norm2(LENS[0])
    require(
        Q(439, 1000) ** 2 < 3 * zmin**2 and hb**2 + rh + 2 * Q(439, 1000) * qb > 1,
        "lens orbit cuts transverse tube",
    )
    # Sigma + a/sqrt(2) > 1.235; (4|w0|²+sigma² k²)^.5 < .176.
    require(
        Q(989, 1000) ** 2 < Q(49, 50) and Q(246, 1000) ** 2 < a2 / 2, "recycler slope"
    )
    require(
        4 * w02 + Q(49, 50) * K * K < Q(176, 1000) ** 2 and Q(613, 1000) ** 2 > R2,
        "recycler intercept",
    )
    i, j, m, t = Q(291, 1000), Q(81, 100), Q(247, 200), Q(8, 25)
    require(
        offset + Q(176, 1000) * Q(613, 1000) < i * m and j * m > 1,
        "recycler rough width",
    )
    for d in (Q(0), t):
        require(
            (1 + 4 * d - 2 * d * d) / 6 - Q(7, 4) * (i + j * d / 2) ** 2 > Q(1, 100),
            "recycler low-deficit slack",
        )
    require(
        (1 + 4 * t - 2 * t * t) / 6 - (Q(7, 12) - Q(7, 9) * t) > Q(1, 100),
        "recycler high-deficit slack",
    )


def check(*, mutate: bool) -> None:
    pts = points(mutate=mutate)
    edges = {(0, 1), (0, 2), (1, 3)}
    for i, j in combinations(range(4), 2):
        d = diff2(pts[i], pts[j])
        if (i, j) in edges:
            require(d == 1, f"missing unit edge {i}-{j}")
        else:
            require(d < 1, f"nonpath distance {i}-{j}")

    c = (*scale(ALPHA, H[0]), *scale(HEIGHT, H[0]))
    # z = HEIGHT - sqrt(519)/50. Only an outward bound is used in cross distances.
    lo, hi = Q(-255, 1000), Q(-254, 1000)
    require(
        lo < hi < HEIGHT and (HEIGHT - hi) ** 2 < Q(519, 2500) < (HEIGHT - lo) ** 2,
        "lender enclosure",
    )
    frame = tuple(scale(Q(-1), h) for h in H)
    for i, p in enumerate(pts):
        w, b = p[:3], p[3:]
        require(norm2(p) < R2 and norm2(b) > CUT**2, f"norm/height {i}")
        # Treat p_i=H_i/(2 sqrt(2)); 1/sqrt(2)<5/7.
        require(
            all(norm2(p) + R2 + max(Q(0), -dot(w, h)) * Q(5, 7) < 1 for h in H),
            f"contact {i}",
        )
        lenses = (
            norm2(sub(w, sub(scale(GAMMA, H[0]), scale(1 / K, v))))
            + max(diff2(b, add(scale(z, H[0]), v)) for z in (lo, hi))
            for v in LENS
        )
        require(all(d < 1 for d in lenses), f"lender {i}")
        s = Q(3, 4) - diff2(p, c)
        require(
            s > 0 and s * s > Q(49, 50) * norm2(perp(add(b, scale(K, w)))),
            f"full circle {i}",
        )
    nearest = tuple(maximum(p[:3], H) for p in pts)
    cones = tuple(maximum(p[3:], frame) for p in pts)
    require(nearest == (1, 0, 1, 0) and cones == (1, 1, 3, 0), "branch labels changed")
    lists = tuple(
        (i, 3 + j) if j else (i,) for i, j in zip(nearest, cones, strict=True)
    )
    require(lists == ((1, 4), (0, 4), (1, 6), (0,)), "branch list encoding")
    require(
        not any(
            fits(lists, edges, cs) and cs != (1, 4, 6, 0) for cs in product(*lists)
        ),
        "path no longer forces the repair",
    )
    require(fits(lists, edges, (1, 4, 6, 0)), "guard repair fails")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "--mutate", action="store_true", help="shorten the x-a unit edge"
    )
    check_constants()
    check(mutate=parser.parse_args().mutate)
    print("PASS: bounds, full lens compatibility, strict lists, unique repair")
