"""Exact scalar replay for the asymmetric shell/strip gap."""
# ruff: noqa: INP001

import sys
from fractions import Fraction as Q

D2 = 3 - Q(1, 65536)
LOW2 = Q(769, 1024)
RLO, RHI = Q(".86602"), Q(".86603")
S, T = Q(1, 5), Q(1, 8)
CIRCLE_SIZE, MENU_SIZE = 1025, 20


def _require(why: str, valid: bool) -> None:  # noqa: FBT001 (predicate)
    if not valid:
        sys.stderr.write(f"FAIL: {why}\n")
        raise SystemExit(1)


def _check(why: str, margin: Q) -> None:
    _require(why, margin > 0)


def _between_radii(radicand: Q, low: Q, high: Q, label: str) -> None:
    # Enclose sqrt(radicand) - sqrt(3)/2 by rational square tests.
    _check(label, radicand - (RHI + low) ** 2)
    _check(label, (RLO + high) ** 2 - radicand)


def _replay(*, mutate: bool) -> None:
    _check("base radial bracket", min(Q(3, 4) - RLO**2, RHI**2 - Q(3, 4)))
    y, p = Q(".855"), Q(".8575")
    _between_radii(3 - S**2, Q(".85"), y, "strip witness radius")
    for a in (Q(1), Q(-1, 2)):
        size = S * S + T * T + 2 * a * S * T
        radicand = 3 - size
        # A mutation enlarges the radical, breaking compatibility to its antipode.
        site_radicand = radicand + (Q(1, 100000) if mutate and a > 0 else 0)
        _require("owner blocker far-antipode identity", size + site_radicand == Q(3))
        low = Q(".83") if a > 0 else Q(".857")
        _between_radii(site_radicand, low, p, "owner blocker radius")
    _check(
        "radius split",
        min(LOW2 - T * T - p * p, LOW2 - y * y, Q(3, 4) + S * S - LOW2),
    )
    _check("norm bounds", 1 - Q(3, 4) - S * S)

    a, b = Q(".452"), Q(".453")
    target = Q(73, 50)
    # Tangency root: 3(3/4 - d^2) = (73/50 - 2d/5)^2.
    _check(
        "low circle tangency root lower",
        3 * (Q(3, 4) - a * a) - (target - 2 * S * a) ** 2,
    )
    _check(
        "low circle tangency root upper",
        (target - 2 * S * b) ** 2 - 3 * (Q(3, 4) - b * b),
    )
    _check("unique root on bracket", (3 + 4 * S * S) * a - 2 * S * target)
    ll, lu = Q(".738"), Q(".74")
    _check(
        "low circle transverse length",
        min(Q(3, 4) - b * b - ll * ll, lu * lu - Q(3, 4) + a * a),
    )
    u = Q(4, 5)
    _check(
        "tangent high transverse length",
        min(Q(5, 8) - u * b, Q(".36") * ll - Q(5, 8) + u * a),
    )
    q = Q(3, 5)
    _check("tangent high unit norm", q * q + u * u - Q(".99999"))

    strict_short = {
        "two owner blockers": 3 * T * T + (2 * p) ** 2,
        "owner blocker and strip witness": T * T + (p + y) ** 2,
        "two strip witnesses": (2 * y) ** 2,
        "circle and owner blocker": (b + T) ** 2 + (lu + p) ** 2,
        "circle and strip witness": b * b + (lu + y) ** 2,
        "tangent high and owner blocker": u * u + T * T + u * T + (q + p) ** 2,
        "tangent high and strip witness": u * u + (q + y) ** 2,
        "tangent high and high shell": u * u + S * S - u * S + (q + RHI) ** 2,
        "two tangent highs": 3 * (u * u + Q(".36") ** 2),
        "noncontact and contact": max(
            2 + u,
            1 + Q(3, 4) + 2 * b,
            1 + Q(3, 4) + S * S + 2 * S,
            1 + LOW2 + 2 * T,
        ),
    }
    for name, bound in strict_short.items():
        _check(name, D2 - bound)
    _check("full orbit defect", 3 * u * u + 4 * q * q - 3)

    e = 3 - D2
    n = CIRCLE_SIZE
    _check("low circle step edge", e - 3 * Q(11, 7 * n) ** 2)
    _check("low circle first nonedge", 3 * (Q(".99") * Q(9, 2 * n)) ** 2 - e)
    _check("small-angle sine bound", Q(".01") - Q(33, 7 * n) ** 2 / 6)
    _check("tangent high has real low edge", e - Q(5, 8) * Q(22, 21 * n) ** 2)
    _check("negative owner at tangent edge", Q(5, 4) - e)

    net, k, v0, v1 = Q(".036"), Q(".73"), Q(".683"), Q(".684")
    _check("axis net chord bound", net * net - Q(1, 2 * MENU_SIZE**2))
    _check("gap direction", min(1 - k * k - v0 * v0, v1 * v1 - 1 + k * k))
    _check("high not in either wing", Q(".71") - RHI * (v1 + net))
    _check("high not in any dual cone", RLO * (k - net) - Q(1, 256))
    _check("high remains residual", Q(2, 5) - Q(1, 20480) - S / 2 + RLO * (k - net))
    _check(
        "three strict owner freezes",
        T + Q(".83") * (k - v1 / 2 - Q(1, MENU_SIZE)) - Q(2, 5),
    )
    _check(
        "strip witness residual in all rolls",
        min(
            Q(2, 5) - Q(1, 20480) - y * (k - v0 / 2 + Q(1, MENU_SIZE)),
            Q(".7") - y * (k + net),
        ),
    )
    _check("strip witness membership", min(v0 - net, Q(".063") - y * net))
    _check("mixed circle residual at its normal", Q(2, 5) - Q(1, 20480) - b + ll / 2)
    _check("circle witness shell direction", RLO * ll * Q(".005") ** 2 - e)
    _check("tangent highs top in circle frame", u + Q(".48") - Q(".36") - Q(2, 5))
    _check("tangent highs not far from circle witness", D2 - Q(19, 8))
    _loan_bounds()
    layer_count = 3 + 2  # Three owners, one high shell, one strip witness.
    total = layer_count * (24 * MENU_SIZE**2 + 2) + CIRCLE_SIZE + 5
    sys.stdout.write(
        f"OK: {total} exact points by formulas, every-frame screen veto and repair\n",
    )


def _loan_bounds() -> None:
    w, b = Q(".21"), Q(".87")
    k = Q(147, 400)
    m = (D2 - w * w - b * b - LOW2) / 2
    g = D2 - 4 * w * w - 2 * b * b
    _check("band screen mixed margin", m)
    _check("band screen high margin", g)
    _check("band screen low positive", m * m - (4 * w * w + b * b) * (LOW2 / 4 + k))
    _check("band screen high positive", m * m - LOW2 * (w * w + b * b / 4 + k))
    _check("band screen high-high", g * g - 4 * b * b * (b * b / 4 + k))

    n, sharp = Q(".999"), Q(".8154")
    net_dot = 1 - Q(1, 4 * MENU_SIZE**2)
    _check("near-unit angular restriction", 3 * (n - sharp * sharp) - (2 - n) ** 2)
    _check(
        "near-unit shell support",
        2 * RLO * net_dot * sharp - (3 - n - Q(".79") + S * (2 - n)),
    )
    p = Q(".857")
    rem = 3 - n - T * T - p * p
    _check("near-unit first pin cap", 2 * p * net_dot * Q(".731") - rem)
    _check("near-unit owner-zero gap", n - Q(".731") ** 2 - Q(".68") ** 2)
    _check(
        "near-unit opposite owner projection",
        n - Q(".731") ** 2 - Q(".5005") ** 2 - Q(".462") ** 2,
    )
    _check("near-unit opposite pin gap", RLO * Q(".462") - Q(".5005") / 2 - Q(".149"))
    _check(
        "near-unit second pin cap",
        2 * p * net_dot * Q(".71") - rem + 2 * T * Q(".149"),
    )
    _check("near-unit own radial length", n - Q(".71") ** 2 - Q(".7") ** 2)
    _check(
        "near-unit signed axial lower",
        n - Q(".71") ** 2 - Q(".15") ** 2 - Q(".687") ** 2,
    )
    _check("near-unit contact conflict", RLO * Q(".687") - Q(".075") - Q(".5005"))
    _check(
        "near-unit short to relevant shell",
        D2 - 1 - Q(".79") + 2 * S * Q(".15") - 2 * RHI * Q(".71"),
    )
    _check("near-unit same owner high", D2 - 2 - 2 * Q(".71") ** 2 + Q(".7") ** 2)
    _check("near-unit same owner low", (D2 - 1 - LOW2) / 2 - Q(".71") * Q(".867"))


if __name__ == "__main__":
    args = sys.argv[1:]
    if args not in ([], ["--mutate"]):
        raise SystemExit(2)
    _replay(mutate=args == ["--mutate"])
