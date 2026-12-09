"""Replay the scalar inequalities in REVIEW_REQUEST.md with exact rationals."""

from argparse import ArgumentParser
from fractions import Fraction as Q


def require(ok: bool, check: str) -> None:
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


def main() -> None:
    """Verify original constants or test a larger, inadmissible arc gap."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate-gap", action="store_true")
    args = parser.parse_args()
    check_guard(Q(1, 100) if args.mutate_gap else Q(1, 10**9))
    check_slab()
    print("Exact guard and slab inequalities OK")  # noqa: T201


if __name__ == "__main__":
    main()
