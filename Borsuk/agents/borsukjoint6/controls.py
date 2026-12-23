"""Exact controls for support tables and two actual closed-branch kernels."""

# Standalone replay: exact constants and tuple witnesses are part of the tests.
# ruff: noqa: INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product

type Vec = tuple[Q, ...]

R2, GUARD, TAU = Q(3, 8), Q(5, 32), Q(1, 100)
H: tuple[Vec, ...] = tuple(
    tuple(Q(x) for x in h) for h in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
)


def need(ok: bool, detail: str) -> None:  # noqa: FBT001
    """Fail even under python -O."""
    if not ok:
        raise SystemExit(detail)


def add(a: Vec, b: Vec) -> Vec:
    """Vector addition."""
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(a: Vec, k: Q) -> Vec:
    """Scalar multiplication."""
    return tuple(k * x for x in a)


def sub(a: Vec, b: Vec) -> Vec:
    """Vector subtraction."""
    return add(a, scale(b, Q(-1)))


def dot(a: Vec, b: Vec) -> Q:
    """Inner product."""
    return sum((x * y for x, y in zip(a, b, strict=True)), Q())


def sq(a: Vec) -> Q:
    """Squared norm."""
    return dot(a, a)


def cross(a: Vec, b: Vec) -> Vec:
    """Three-dimensional cross product."""
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def winners(a: Vec) -> frozenset[int]:
    """All closed tetrahedral score winners."""
    scores = tuple(dot(a, h) for h in H)
    return frozenset(i for i, score in enumerate(scores) if score == max(scores))


def extends_triple(cones: tuple[frozenset[int], ...], *, lender_d: bool) -> bool:
    """Every pair of these three actual high sites is a common-nearest unit pair."""
    for d0, d1 in product((False, True), repeat=2):
        flags = (d0, d1, lender_d)
        if sum(flags) < 2:
            continue
        if all(
            not (flags[i] and flags[j] and cones[i] & cones[j])
            for i, j in combinations(range(3), 2)
        ):
            return True
    return False


def tie_test() -> None:
    """Shared lender at the intersection of all three dedicated cones."""
    q = Q(3, 10)
    need(q**2 + Q(1, 4) < R2, "P vertices fit")
    need(3 * q**2 > (q**2 + Q(3, 4) - R2) ** 2, "lender fits")
    need(Q(3, 4) > (q + GUARD) ** 2 and q > GUARD, "all high")
    need(Q(1, 4) + Q(3, 4) == 1, "three unit pairs")
    need(Q(1, 2) > 16 * q**2 / 3, "strict opposite dedicated winners")
    cones = (frozenset({1}), frozenset({2}), frozenset({1, 2, 3}))
    need(
        not extends_triple(cones, lender_d=True),
        "both actual dedicated arrows are needed",
    )
    need(
        extends_triple(cones, lender_d=False), "allowing the other lender sign repairs",
    )
    need(
        extends_triple((*cones[:2], frozenset({1})), lender_d=True),
        "dropping legal ties changes the extension result",
    )


def contact_cap(x: Vec, h: Vec) -> Q:
    """Bound the actual contact distance squared from above."""
    root_low = Q(14142135623, 10**10)
    need(root_low**2 < 2, "outward radical bound")
    return sq(x) + R2 + max(Q(), -dot(h, x[:3])) / root_low


def arc_test() -> None:
    """Check the actual two-sheet fixture and its compact one-loan repair."""
    c = (*scale(H[0], Q(3, 100)), *scale(H[0], Q(201, 1000)))
    u0 = (Q(7, 20), Q(-7, 20), Q())

    def lift(u: Vec) -> Vec:
        return (*scale(u, Q(1, 7)), *u)

    u1 = cross(H[0], u0)
    at_end = scale(
        add(scale(u0, 1 - 3 * TAU**2), scale(u1, 2 * TAU)), 1 / (1 + 3 * TAU**2),
    )
    e0, e1 = lift(u0), scale(lift(at_end), Q(-1))
    need(
        sq(u1) == 3 * sq(u0) and dot(u1, u0) == 0, "entire phase rotates isometrically",
    )
    need(sq(e0) == sq(e1) == Q(1, 4), "half-unit radius")
    need(dot(c, e0) == dot(c, lift(u1)) == 0, "centre orthogonal to phase")
    need(
        sq(c) + Q(1, 4) < R2 and sq(u0) > GUARD**2, "all phase points fit and are high",
    )
    need(Q(1, 75) < Q(3, 25) ** 2, "strict contact 0 for the full arcs")
    arc_cap = sq(c) + Q(1, 4) + R2 + Q(3, 20) / Q(7, 5)
    need(arc_cap < Q(99, 100), "uniform strict contact bound for both arcs")
    need(
        all(
            dot(sub(H[0], h), c[3:]) - abs(dot(sub(H[0], h), u0)) > 6 * TAU
            for h in H[1:]
        )
        and 12 * sq(u0) < 4,
        "each closed phase has only dedicated winner 0",
    )
    v = tuple(Q(x, 5000) for x in (91, 89, -180))
    z = (
        *sub(scale(H[0], Q(1, 10)), scale(v, Q(7))),
        *add(scale(H[0], Q(45, 1000)), v),
    )
    p = (Q(), Q(), Q(), *scale(H[0], Q(-1, 2)))
    g = sub(p, scale(z, 2 * dot(p, z) / sq(z)))
    k = Q(2, 3) + Q(1, 10**6)
    lam = (3 * k / 2 - 1) / (1 + 3 * k**2 / 4)
    gamma = 1 - k * lam
    need(Q(1, 10**6) < lam < Q(2, 10**6), "strict lender deficit")
    need(
        dot(g, e0) == dot(g, lift(u1)) == 0 and sq(g) == Q(3, 4),
        "normal lender offset",
    )
    need((Q(1, 2) + lam) ** 2 + 3 * gamma**2 / 4 == 1, "exact unit pin identity")

    lenders = tuple(sub(add(c, scale(g, gamma)), scale(e, 2 * lam)) for e in (e0, e1))
    for h in lenders:
        need(sq(h) < R2 and sq(h[3:]) > GUARD**2, "lenders fit and are high")
        need(winners(h[:3]) == {0} and winners(h[3:]) == {1}, "strict lender branches")
        need(all(contact_cap(h, q) < 1 for q in H), "strict lender contact bounds")
        need(contact_cap(h, H[0]) < Q(99, 100), "repair's common-contact bound")
    need(sq(sub(*lenders)) <= 4 * lam**2 < 1, "lender pair strict")
    need(1 - 3 * TAU**2 > 0, "contacted minus arc is opposite the retained plus loan")
    need(max(3 * TAU**2, Q(99, 100)) < 1 - lam, "one-loan repair cutoff")
    need(3 * TAU < 1, "opposed arcs admit one polar frame for every roll")


def scale_test() -> None:
    """Check sharp near-pair displacement and an activated radius mark."""
    for delta in (Q(1, 16), Q(1, 256), Q(1, 65536)):
        t2 = delta - delta**2 / 4
        need((1 - delta / 2) ** 2 + t2 == 1, "cross unit edges")
        need((delta / 2) ** 2 + t2 == delta, "square-root endpoint error attained")
        need((1 - delta) ** 2 / 4 + t2 <= R2, "both near endpoints fit")
        need((1 - delta) ** 2 < 1, "near edge is not already unit")
    p, q, x, y = (Q(i, 1000) for i in (613, -387, 612, -386))
    need(p - q == 1, "oriented support pair")
    need(1 - Q(1, 16) ** 2 <= x - y < 1, "near pair meets the table cutoff")
    need(p**2 + R2 < 1 and max(x**2, y**2, q**2) < R2 < p**2, "support without clip")
    need(p - x < Q(1, 16), "outside endpoint is within the padded mark")


def main() -> None:
    """Run controls, or intentionally reject a weakened replacement."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--negative",
        choices=("drop-ties", "linear-error", "unexpanded-radius"),
    )
    args = parser.parse_args()
    if args.negative == "drop-ties":
        want = (frozenset({1}), frozenset({2}), frozenset({1}))
        need(
            not extends_triple(want, lender_d=True),
            "tie-free replacement falsely accepts the lender sign",
        )
    elif args.negative == "linear-error":
        e = Q(1, 65536)
        need(e <= (2 * e) ** 2, "linear endpoint error fails on the sharp control")
    elif args.negative == "unexpanded-radius":
        need(
            Q(613, 1000) ** 2 <= R2,
            "unexpanded radius loses the support approximation",
        )
    else:
        tie_test()
        arc_test()
        scale_test()
        print("PASS: tied loop, connected arcs, one-loan repair, sharp endpoint scale")


if __name__ == "__main__":
    main()
