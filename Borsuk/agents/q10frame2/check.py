"""Exact scalar checks for the Q10 two-replacement cap and retagged shell."""
# ruff: noqa: INP001

from fractions import Fraction as Q
from math import gcd
from sys import argv
from typing import Never

EPS = Q(1, 65536)
DIAM2 = Q(3)
D2 = DIAM2 - EPS
LOW2 = Q(769, 1024)
CUT = Q(2, 5) - Q(1, 20480)
S, T = Q(13, 50), Q(1, 8)
RLO, RHI = Q(".86602"), Q(".86603")
MENU, N = 20, 1025
THETA = 1 - Q(1, 4 * MENU**2)
PI_HI = Q(22, 7)


def fail(reason: str) -> Never:
    """Fail with a diagnostic even under -O."""
    message = f"FAIL: {reason}"
    raise SystemExit(message)


def positive(label: str, margin: Q) -> None:
    """Require a strictly positive rational."""
    if margin <= 0:
        fail(f"{label} ({margin})")


def radial(label: str, radicand: Q, lo: Q, hi: Q) -> None:
    """Bound sqrt(radicand) - sqrt(3)/2."""
    positive(label, min(radicand - (RHI + lo) ** 2, (RLO + hi) ** 2 - radicand))


def witness(*, mutate: bool) -> None:
    """Prove bracketed geometry and the frame-independent veto margins."""
    positive("sqrt(3)/2", min(Q(3, 4) - RLO**2, RHI**2 - Q(3, 4)))
    y, p0, p = Q(".847"), Q(".824"), Q(".852")
    radial("strip witness", 3 - S**2, Q(".846"), y)
    for cosine, lo, hi in [(Q(1), Q(".822"), p0), (Q(-1, 2), Q(".851"), p)]:
        w2 = S**2 + T**2 + 2 * S * T * cosine
        radicand = 3 - w2 + (Q(1, 100000) if mutate and cosine > 0 else 0)
        if radicand + w2 != DIAM2:
            fail("pin antipodal diameter identity")
        radial("pin", radicand, lo, hi)
    positive("low roles", min(LOW2 - T**2 - p**2, LOW2 - y**2))
    positive("high role", Q(3, 4) + S**2 - LOW2)
    positive("exterior shell", min(S - Q(".21"), Q(".82") - Q(3, 4) - S**2))

    dl, du = Q(".562"), Q(".565")
    ll, lu = Q(".655"), Q(".660")
    target = Q(3, 2) - S**2
    positive("circle lower bracket", 3 * (Q(3, 4) - dl**2) - (target - 2 * S * dl) ** 2)
    positive("circle upper bracket", (target - 2 * S * du) ** 2 - 3 * (Q(3, 4) - du**2))
    positive(
        "circle tangency uniqueness",
        min(target - 2 * S * du, (3 + 4 * S**2) * dl - 2 * S * target),
    )
    positive("circle radial lower", Q(3, 4) - du**2 - ll**2)
    positive("circle radial upper", lu**2 + dl**2 - Q(3, 4))
    n, a, b = Q(".98"), Q(".8"), Q(".584")
    ml, mu, t = Q(".27"), Q(".29"), (Q(9, 4) - n) / 2
    positive(
        "asymmetric high coordinates",
        min(
            t - a * du - ml * lu,
            mu * ll - t + a * dl,
            n - a**2 - mu**2,
            b**2 - n + a**2,
        ),
    )
    positive("asymmetric high far edge", EPS - t * (PI_HI / (3 * N)) ** 2)
    positive("incompatible full orbit completion", 3 * a**2 + 4 * (n - a**2) - 3)
    positive("frozen lows short to O", D2 - n - LOW2 - 2 * b * Q(".867"))
    short = {
        "radial low": max((2 * y) ** 2, T**2 + (y + p) ** 2, 3 * T**2 + (2 * p) ** 2),
        "circle to radial": max(du**2 + (lu + y) ** 2, (du + T) ** 2 + (lu + p) ** 2),
        "asymmetric high to radial lows": max(
            a**2 + (b + y) ** 2, a**2 + T**2 + a * T + (b + p) ** 2,
        ),
        "asymmetric high to shell": a**2 + S**2 - a * S + (b + RHI) ** 2,
        "asymmetric high pair": 3 * (a**2 + mu**2),
        "noncontacts to contacts": max(
            1 + LOW2 + 2 * T, Q(7, 4) + 2 * du, Q(7, 4) + S**2 + 2 * S, 1 + n + a,
        ),
    }
    for label, bound in short.items():
        positive(label, D2 - bound)

    net, z, v0, v1 = Q(".036"), Q(".73"), Q(".683"), Q(".684")
    positive("menu chord bound", net**2 - 2 * (1 - THETA))
    positive("strip direction", min(1 - z**2 - v0**2, v1**2 + z**2 - 1))
    positive("residual exterior high", CUT - S / 2 + RLO * (z - net))
    positive("old wings", Q(".624") - RHI * (v1 + net))
    positive("old dual-sector", RLO * (z - net) - Q(".6"))
    positive("three A deletions", T + Q(".822") * (z - v1 / 2 - Q(1, MENU)) - Q(2, 5))
    positive(
        "strip witness residual",
        min(CUT - y * (z - v0 / 2 + Q(1, MENU)), Q(".7") - y * (z + net)),
    )
    positive("strip witness membership", min(v0 - net, Q(".063") - y * net))


def graph_and_caps() -> None:
    """Check graph separations and the two replacement / angular support bounds."""
    tiny_angle = 3 * PI_HI / (2 * N)
    positive("sine lower bracket", Q(".01") - tiny_angle**2 / 6)
    positive("odd cycle edge", EPS - 3 * (PI_HI / (2 * N)) ** 2)
    positive("odd cycle nonedge", 3 * (Q(".99") * Q(9, 2 * N)) ** 2 - EPS)
    if gcd((N - 1) // 2, N) != 1:
        fail("cycle splits")
    positive("radial unique antipodes", Q(1, 12 * MENU**2) - EPS / (RLO * Q(".822")))
    positive("circle tangency unique menu site", min(
        Q(".013") ** 2 - EPS / (Q(".2") * Q(".452")),
        Q(".006") ** 2 - EPS / (RLO * Q(".655")),
        Q(1, MENU**2 + 1) - Q(".019") ** 2,
        2 * (Q(3, 2) - S**2) * (Q(".99") * Q(3, N)) ** 2 - EPS,
    ))
    positive("no old triangle", (D2 - 1 - Q(".82")) ** 2 - (4 - D2) * Q(".82"))
    positive("short if replacement radial <=.1", D2 - Q("1.2") ** 2 - Q(".967") ** 2)
    positive(
        "radial witnesses near equatorial axes",
        Q(".033") ** 2 - Q(".867") ** 2 * (2 * (1 - THETA) + EPS / Q(".0822")),
    )
    positive("circle far bearings", Q(".006") ** 2 - (PI_HI / N) ** 2 - EPS / Q(".624"))
    positive(
        "two far contacts force a frozen replacement",
        min(Q(".006") ** 2 - 1 + (D2 - 2) ** 2, D2 - 2 - Q(".006") - CUT),
    )
    positive(
        "no circle far bearing near opposite far contact",
        min(
            Q(1, 2) - EPS / 2 - Q(".4999"),
            Q(".452") * Q(".487") - Q(".74") + Q(".624"),
        ),
    )
    positive("favourable sign: axial height", Q(".005") - Q(".74") * Q(".006"))
    positive("favourable sign: low height", CUT - Q(".453") + Q(".1"))
    positive("sign: lateral norm", Q(".738") ** 2 - Q(".1") ** 2 - Q(".73") ** 2)
    positive("favourable sign: high height", CUT - Q(".453") - Q(".005") + Q(".365"))

    positive("supported high radial norm", LOW2 - Q(".45") ** 2 - Q(".74") ** 2)
    positive("far neighbour radial norm", D2 - 2 - 2 * (Q(".45") + Q(".049")))
    positive("far neighbour total norm", D2 - Q("1.732") ** 2)
    positive("menu supports the relaxed dot", THETA - Q(".999"))
    positive("antipodal gap", Q(".05") ** 2 - Q(".002") - EPS / Q(".03626"))
    positive("polar height", 1 - Q(".1") ** 2 - Q(".994") ** 2)
    positive("W norm with small b", Q(".732") ** 2 - Q(".09") ** 2 - Q(".726") ** 2)
    positive(
        "positive polar score",
        min(
            Q(".366") + Q(".394") * Q(".09") - Q(2, 5),
            Q(".363") + Q(".894") * Q(".049") - Q(2, 5),
        ),
    )


def main() -> None:
    """Replay both the geometric and scalar parts of the proof."""
    if argv[1:] not in ([], ["--mutate"]):
        fail("usage: check.py [--mutate]")
    graph_and_caps()
    witness(mutate=bool(argv[1:]))
    total = 5 * ((2 * MENU + 1) ** 3 - (2 * MENU - 1) ** 3) + N + 5
    print(f"OK: {total} points; two-replacement cap, veto and angular support")  # noqa: T201


if __name__ == "__main__":
    main()
