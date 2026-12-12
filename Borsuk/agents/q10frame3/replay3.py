"""Exact checks for the one-small-edge transverse owner cover."""
# ruff: noqa: INP001, PLR2004

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

EPS = Q(1, 65536)
D2 = 3 - EPS
HALF = (1 - EPS) / 2
CUT = Q(".4") - Q(1, 20480)
AXIS = Q(".49")
ROLL = Q(29, 32)
RHO2 = Q(3, 4)
P_MAX = Q(".872")


def require(ok: bool, label: str) -> None:  # noqa: FBT001
    """Reject a failed comparison even under optimization."""
    if not ok:
        raise SystemExit(label)


def root_gt(square: Q, lower: Q) -> bool:
    """Compare a nonnegative radical to a rational."""
    return square >= 0 and (lower < 0 or square > lower**2)


def roots_ge(s: Q, t: Q, lower: Q) -> bool:
    """Compare a sum of two nonnegative radicals to a rational."""
    gap = lower**2 - s - t
    return min(s, t) >= 0 and (lower <= 0 or gap <= 0 or 4 * s * t >= gap**2)


def frame() -> None:
    """Check the axis, roll and frozen classes other than top/strip."""
    small = Q(".17")
    sep = Q(".47")
    cross = Q(".515")
    require(small < HALF and HALF**2 - small**2 > sep**2, "small edge")
    require(cross**2 > (2 - 2 * sep) / 4, "cross dot")
    require((1 - cross) / 2 > AXIS**2, "common axis")
    require(RHO2 < ROLL**2 < 1, "roll angle")
    require(root_gt(Q(549), 64 * Q(".819") - 29), "second ray")
    require((1 + Q(".732")) ** 2 < D2, "far endpoint norm")
    require(AXIS**2 + P_MAX**2 > 1, "lateral projection")
    require(Q(".382") == P_MAX - AXIS, "negative score factor")
    require((Q(".9") - Q(".464")) ** 2 > 1 - Q(".9") ** 2, "axial score")
    require(Q(".89") * Q(".464") > Q(".4"), "axial top")
    band, bperp = Q(".7"), Q(".715")
    wa, ba = Q(".358"), Q(".281")
    require(bperp**2 + band**2 > 1, "band transverse bound")
    require(bperp / 2 < wa and P_MAX * bperp - AXIS * band < ba, "band dot")
    require(wa**2 + ba**2 < HALF**2, "band short")
    rho_lo, rho_hi = Q(".866"), Q(".867")
    require(rho_lo**2 < RHO2 < rho_hi**2, "rho enclosure")
    require(AXIS * rho_lo - P_MAX / 2 >= -Q(".012"), "upper patch centre")
    require(AXIS / 2 - rho_hi * ROLL * P_MAX >= -Q(".441"), "lower patch centre")
    require(2 + 2 * (Q(".441") + Q(".03")) < D2, "patch short")
    require(Q("1.73") ** 2 < D2, "central short")


def cone(a: Q, d: Q) -> tuple[Q, Q]:
    """Return the rational and squared radical terms of the owner floor."""
    return (a / 2, Q(0)) if a <= d else (d / 2, RHO2 * (a**2 - d**2))


def capacity(*, mutate: bool) -> None:
    """Check the five norm bands, with separate last-band roll factors."""
    last = "1.25" if mutate else "1.261"
    rows = (
        (".732", ".78", "1", "0", "1", "1", ".892", ".5", ".819"),
        (".78", ".85", ".893", "0", "1", "1", ".751", ".835", ".819"),
        (".85", ".89", ".752", "0", ".9", "1", ".678", "1", ".819"),
        (".89", ".95", ".679", "0", ".85", "1.203", ".577", "1.19", ".819"),
        (".95", "1", ".578", "0", ".85", "1.277", ".49999", "1.261", "0.90625"),
        (".95", "1", ".578", ".17", ".85", "1.203", ".49999", last, ".819"),
    )
    for row in rows:
        lo, hi, d, a0, a1, factor, k, q, kap = map(Q, row)
        require((2 - EPS - hi**2) / (2 * hi) > k, f"far dot: {hi}")
        if d < 1:
            require((2 - lo**2) / (2 * lo) < d, f"cone support: {hi}")
        if a1 < 1:
            base, sq = cone(a1, d)
            drag = Q(".25")
            require(drag**2 > Q(".382") ** 2 * (1 - a1**2), f"top drag: {hi}")
            require(root_gt(sq, Q(".4") / lo + drag - base), f"cone top: {hi}")
        for alpha in (AXIS, Q(1) if factor == 1 else Q(".9")):
            f_ok = roots_ge(kap**2 * (1 - alpha**2), Q(0), factor - alpha)
            require(f_ok, f"roll factor: {hi}")
        for a in (a0, min(a1, max(a0, d)), a1):
            base, sq = cone(a, d)
            ok = roots_ge(sq, factor**2 * (1 - a**2), q - base)
            require(ok, f"owner cone dot: {hi}, a={a}")
        require(0 < k < 1 and q > 0 and q**2 < 3, f"capacity domain: {hi}")
        ok = (CUT + k * q) ** 2 > (1 - k**2) * (3 - q**2)
        require(ok, f"owner cone capacity: {hi}")


Point = tuple[Q, Q, Q, Q, Q]


def dot(x: Point, y: Point) -> Q:
    """Use exact Cartesian coordinates scaled by (1, √3, 1, √3, √3)."""
    return sum((s * u * v for s, u, v in zip((1, 3, 1, 3, 3), x, y, strict=True)), Q(0))


def fixture(*, mutate: bool) -> None:
    """Check the full nine-site input and failure of the old cap."""
    zero, one, h = Q(0), Q(1), Q(1, 1024)
    r = 1 - h**2
    tilt = -h if mutate else h
    x: dict[str, Point] = {"a0": (one, zero, zero, zero, zero)}
    for i, sign in enumerate((1, -1), 1):
        half = Q(sign, 2)
        x[f"a{i}"] = (-one / 2, half, zero, zero, zero)
        x[f"l{i}"] = (zero, zero, zero, zero, half)
        x[f"u{i}"] = (zero, zero, -one / 2, half, zero)
        x[f"v{i}"] = (-r / 2, r * half, tilt, zero, zero)
    require(all(dot(p, p) <= 1 for p in x.values()), "fixture ball")
    far = set()
    for i, j in combinations(sorted(x), 2):
        p, q = x[i], x[j]
        dsq = dot(p, p) + dot(q, q) - 2 * dot(p, q)
        require(dsq <= 3, f"fixture diameter: {i},{j}")
        if dsq >= D2:
            far.add((i, j))
    expected = set(combinations(("a0", "a1", "a2"), 2))
    expected.update((f"a{j}", f"v{i}") for i in (1, 2) for j in (0, 1, 2) if j != i)
    expected.update({("l1", "l2"), ("u1", "u2"), ("v1", "v2")})
    require(far == expected, "fixture full far graph")
    require(Q(3, 4) <= Q(769, 1024) < r**2 + h**2, "fixture split")
    require(r > Q(".17") and r - 2 * h > Q(".4"), "large endpoints always top")
    for i in (1, 2):
        for j in (1, 2):
            u, v = x[f"u{i}"], x[f"v{j}"]
            require(u[:2] == (zero, zero), "small exterior endpoint")
            require(u[2] ** 2 + 3 * u[3] ** 2 == 1, "unit transverse u")
            require(abs(v[2]) == h and v[3:] == (zero, zero), "axial transverse v")
            cross = u[2] * v[2] / h
            require(cross == -Q(1, 2), "old common cap restored")
            require((1 + cross) / 2 < Q(".6") ** 2, "old cap fails")


def main() -> None:
    """Replay finite geometry and margins, or reject a negative control."""
    args = argv[1:]
    modes = ([], ["--mutate-cap"], ["--mutate-capacity"])
    require(args in modes, "usage: replay3.py [--mutate-cap | --mutate-capacity]")
    fixture(mutate=args == ["--mutate-cap"])
    frame()
    capacity(mutate=args == ["--mutate-capacity"])
    print("OK: nine-site old cap failure; asymmetric roll and actual owner margins")  # noqa: T201


if __name__ == "__main__":
    main()
