"""Replay the uniform scalar margins for a two-edge owner-loan cap."""
# ruff: noqa: INP001, PLR2004

from fractions import Fraction as Q
from sys import argv

EPS = Q(1, 65536)
D2 = 3 - EPS
CUT = Q(2, 5) - Q(1, 20480)
SMALL = Q(".17")
RHO2 = Q(3, 4)
LAMBDA_MIN = Q(".732")
AXIS = Q(".6")
BAND = Q(".7")


def require(ok: bool, label: str) -> None:  # noqa: FBT001
    """Reject a failed strict comparison under any interpreter options."""
    if not ok:
        raise SystemExit(label)


def sqrt_gt(square: Q, lower: Q) -> bool:
    """Test whether a nonnegative radical exceeds a rational."""
    return square >= 0 and (lower < 0 or square > lower**2)


def projection() -> None:
    """Check transverse separation and the four-endpoint pigeonhole bound."""
    half = (1 - EPS) / 2
    separation = Q(".47")
    require(half > SMALL and half**2 - SMALL**2 > separation**2, "edge projection")
    cross = -(2 - 2 * separation) / 4
    require((1 + cross) / 2 > AXIS**2, "common transverse bisector")
    require((1 + LAMBDA_MIN) ** 2 < D2, "norm from a far edge")


def top_cases() -> None:
    """Check that the cases needing no loan are strictly top."""
    require(LAMBDA_MIN * Q(".233") > SMALL, "small endpoint ratio")
    require(1 - Q(".233") ** 2 > Q(".491") ** 2, "small endpoint transverse ratio")
    require(Q(".872") ** 2 + Q(".491") ** 2 > 1, "low mate transverse ratio")
    for lower, alpha, diff in ((".732", ".93", ".562"), (".9", ".9", ".464")):
        a0, d = Q(alpha), Q(diff)
        require(a0 > d and (a0 - d) ** 2 > 1 - a0**2, f"axial score: {alpha}")
        require(Q(lower) * d > Q(".4"), f"axial top: {alpha}")
    require(
        sqrt_gt(1 - Q(".872") ** 2, (Q(".562") - Q(".872") / 2) / Q(".562")),
        "low-case concavity endpoint",
    )
    require(Q(".464") < Q(1, 2), "higher-norm axial endpoint")
    require(Q(".866") ** 2 < RHO2, "rho lower bound")
    rows = ((".9", ".77", ".639"), (".95", ".70", ".715"))
    for row in rows:
        lam, aw, tu = map(Q, row)
        require(3 * (lam * aw) ** 2 > (2 - lam**2) ** 2, f"contact cone: {lam}")
        require(tu**2 > 1 - aw**2, f"lateral upper bound: {lam}")
        require(lam * (Q(".866") * aw - Q(".2") * tu) > Q(".4"), f"contact top: {lam}")


def capacity(*, mutate: bool) -> None:
    """Check each row of the owner-loan argument."""
    q_last = "1.25" if mutate else "1.261"
    rows = (
        (".732", ".9", ".872", ".93", "1.248", ".661", "1.04", ".491"),
        (".9", ".95", ".77", ".9", "1.277", ".577", "1.19", ".638"),
        (".95", "1", ".70", ".9", "1.277", ".49999", q_last, ".714"),
    )
    for row in rows:
        lo, hi, aw, al, factor, k, q, tmin = map(Q, row)
        require((2 - EPS - hi**2) / (2 * hi) > k, f"far dot: {hi}")
        for alpha in (AXIS, al):
            axis_bound = sqrt_gt(RHO2 * (1 - alpha**2), factor - alpha)
            require(axis_bound, f"axis factor: {hi}")
        owner_bound = sqrt_gt(1 - aw**2, (q - aw / 2) / factor)
        require(factor > q and owner_bound, f"owner dot: {hi}")
        require(0 < k < 1 and q > 0 and q**2 < 3, f"capacity domain: {hi}")
        cap_bound = (CUT + k * q) ** 2 - (1 - k**2) * (3 - q**2)
        require(cap_bound > 0, f"top/strip capacity: {hi}")
        if hi == Q(".9"):
            require(k - SMALL == tmin, "low mate band ratio")
        else:
            require(1 - aw**2 > tmin**2, f"band ratio: {hi}")
        zmin = Q(".215") if lo < Q(".9") else Q(".344")
        require(AXIS * lo * tmin > zmin, f"z: {hi}")
        band_bound = (AXIS * lo * tmin + BAND) ** 2 - (2 * hi**2 - 1 + EPS)
        require(band_bound > 0, f"band loan: {hi}")


def patches() -> None:
    """Check both polar patch centre classes and the central loan."""
    p_upper = Q(".8")
    require(AXIS**2 + p_upper**2 == 1, "lateral projection")
    require((p_upper / 2) ** 2 < RHO2 * AXIS**2, "upper patch centre")
    require(AXIS / 2 - RHO2 * p_upper == -Q(".3"), "lower patch centre")
    require(2 + 2 * (Q(".3") + Q(".03")) < D2, "patch margin")
    require((1 + Q(".73")) ** 2 < D2, "central margin")


def main() -> None:
    """Replay all scalar margins or reject the negative control."""
    require(argv[1:] in ([], ["--mutate"]), "usage: replay2.py [--mutate]")
    projection()
    top_cases()
    capacity(mutate=bool(argv[1:]))
    patches()
    print("OK: common transverse bisector; three actual owner-loan margins")  # noqa: T201


if __name__ == "__main__":
    main()
