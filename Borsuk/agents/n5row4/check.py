"""Replay exact inequalities and the eight-point residual in REVIEW_REQUEST.md."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product


def require(ok: bool, check: str) -> None:  # noqa: FBT001
    """Fail closed, including under python -O."""
    if not ok:
        raise SystemExit(check)


def rotation(t: Q) -> tuple[Q, Q]:
    """Return cosine and sine from the tangent of the half-angle."""
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def check_guard(gap: Q) -> None:
    """Check admissibility and the angles of the three shallow patches."""
    a, t, c = Q(255, 514), Q(16, 257), Q(31, 200)
    q_sq = c * c + t * t
    co, si = rotation(Q(1, 10_000))
    cg, sg = rotation(gap)
    cb, sb = (c * c - t * t) / q_sq, 2 * c * t / q_sq
    require(a * a + t * t == Q(1, 4), "chord identity")
    require(Q(1, 36) < q_sq < Q(1, 25), "shallow height")
    slack = Q(3, 8) - c * c
    require(slack > 0 and a * a * (co + si) ** 2 < 2 * slack**2, "contact bound")
    require((t * cg + c * sg) ** 2 < t * t + a * a * si * si, "cross chord")
    require(4 * a * a * si * si + 4 * q_sq < 1, "same-sign patch bound")
    # v differs from its axis by less than theta < 1/5000.
    require(Q(1, 2) < Q(71, 100) ** 2, "square root bound")
    require(0 < a < Q(1, 2) and Q(71, 100) + Q(1, 5000) < Q(3, 4), "cross axis")
    require(Q(3, 4) ** 2 + 4 * q_sq < 1, "cross patch bound")
    require(Q(3, 128) < Q(1, 36), "orbit axial norm")
    require(Q(75, 128) + Q(1, 4) < 1, "orbit contact bound")
    require(Q(4, 9) + Q(49, 100) < 1, "orbit patch bound")
    require(c > t > 0 and 0 < gap < 1, "arc branch")
    require(cb * cg - sb * sg > Q(18, 25), "patch angular extent")
    require(Q(1, 2) < Q(283, 400) ** 2, "cosine of pi/4")
    require(Q(18, 25) - Q(283, 400) == Q(1, 80), "cosine gap")
    require(Q(16, 5) / 64 == Q(1, 20), "four angle deficits")
    require(1 + Q(1, 64) + Q(1, 4) < Q(4, 3), "separation of patch centres")


def check_slab() -> None:
    """Check the double-cap gap at full strip width 3/8."""
    k, loss = 2 * Q(7, 32) ** 2, Q(3, 8) ** 2 / 2
    eps = Q(1, 1536)
    d = Q(1, 4) + eps / 2 - k
    require(Q(5, 6) + k + loss == 1 - eps, "slab contact gap")
    require(d >= 0 and k - loss - d * d > eps, "slab cap gap")


def check_core() -> None:
    """Check core height, saturation, and the shifted planar gap."""
    tau, h, d = Q(997, 1000), Q(5, 32), Q(9, 200)
    f_low = (1 - 2 * h * h) / (4 * (1 + 2 * d) ** 2) - d * d
    require(min(f_low, (1 + 4 * d - 2 * d * d) / 6) > Q(39, 200), "mixed bound")
    require(4 * h * h * Q(3, 8) < Q(24, 125) ** 2, "mixed transverse product")
    require(Q(51, 50) - h * h < tau, "sector gap")
    r, psi, e = Q(247, 750), Q(11, 500), Q(3, 50)
    angle_bound = -Q(1, 2) + psi * psi / 4 - Q(43, 50) * (psi - psi**3 / 6)
    require(Q(43, 50) ** 2 < Q(3, 4), "sine factor")
    require(angle_bound < 1 - 1 / (2 * r), "planar angle bound")
    eps = Q(1, 250) + Q(29, 50) * 2 * psi
    require(Q(1, 3) < Q(29, 50) ** 2 and (1 + eps) ** 2 < 1 + e, "planar site shift")
    require((Q(4, 3) - 3 * r) / 2 < Q(1, 5), "planar near-pair deficit")
    require(Q(1, 3) - 2 * e - Q(1, 10) > 0, "planar deficit bracket")
    require(Q(1, 9) - 4 * e / 3 - 2 * e * e > 1 - 3 * r, "planar pair gap")
    require(3 * r + Q(1, 100) == Q(499, 500), "planar lift")
    tip_bound = Q(7, 12)
    require(Q(17, 50) < tip_bound**2, "tip norm")
    require((tip_bound + Q(2, 5)) ** 2 < tau, "tip to square")


Point = tuple[int, int, int, int, int]


def distance_sq(x: Point, y: Point) -> Q:
    """Squared distance after the common scale 1/sqrt(8)."""
    return Q(sum((a - b) ** 2 for a, b in zip(x, y, strict=True)), 8)


def check_residual() -> None:
    """Check all 28 pairs and actual nearest lists for F."""
    contacts: list[Point] = [(a, b, a * b, 0, 0) for a, b in product((-1, 1), repeat=2)]
    added: list[Point] = [(a, 0, 0, b, a * b) for a, b in product((-1, 1), repeat=2)]
    points = contacts + added
    require(len(set(points)) == len(points), "residual distinctness")
    zero: Point = (0, 0, 0, 0, 0)
    require(all(distance_sq(x, zero) == Q(3, 8) for x in points), "residual sphere")
    core: set[Point] = set()
    nearest: dict[Point, set[int]] = {}
    for x in points:
        ds = [distance_sq(x, p) for p in contacts]
        nearest[x] = {i for i, d in enumerate(ds) if d == min(ds)}
    for x, y in combinations(points, 2):
        d = distance_sq(x, y)
        want = Q(1, 2) if (x in contacts) != (y in contacts) and x[0] == y[0] else Q(1)
        require(d == want, "residual pair")
        if d == 1 and nearest[x] & nearest[y]:
            core.update((x, y))
    require(core == set(added), "residual core")


def main() -> None:
    """Verify original constants or test a larger, inadmissible arc gap."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate-gap", action="store_true")
    args = parser.parse_args()
    check_guard(Q(1, 100) if args.mutate_gap else Q(1, 10**9))
    check_slab()
    check_core()
    check_residual()
    print("Exact guard, slab and core inequalities OK")  # noqa: T201


if __name__ == "__main__":
    main()
