"""Exact scalar replay for the sparse Q10 shell and both repairs."""
# ruff: noqa: INP001

from fractions import Fraction as Q
from math import gcd
from sys import argv

from check import D2, EPS, LOW2, PI_HI, RHI, RLO, fail, positive, radial

S, T = Q(".29"), Q(".209")
ROWS, COLS, MENU, CIRCLE = 12, 128, 38, 1025
BETA_DEN = 25
TOP = Q(".4") - Q(1, 20480)
PR0, QR0, QR1 = Q(".792"), Q(".793"), Q(".8467")
Y, Y_COARSE = Q(".846"), Q(".866")
COVER, NET, COARSE = Q(".134"), Q(".019"), Q(".556")
THETA = 1 - COVER**2 / 2
SUPPORT = Q(".948")
DL, DU, LL, LU = Q(".610"), Q(".615"), Q(".609"), Q(".615")
A, N, B = Q(".8"), Q(".98"), Q(".584")


def shape(den: int) -> None:
    """Check mode separation, angular coverage and the tilted far defect."""
    positive("rho", min(Q(3, 4) - RLO**2, RHI**2 - Q(3, 4)))
    positive(
        "latitude net",
        COVER**2 - (PI_HI / (2 * ROWS)) ** 2 - (PI_HI / COLS) ** 2,
    )
    positive("low cube net", NET**2 - Q(1, 2 * MENU**2))
    positive("meridian neighbour", Q(1, ROWS) - Q(2, den))
    b0, b1 = Q(3, den), PI_HI / den
    positive("defect cosine < .993", Q(".993") - 1 + b0**2 / 2 - b1**4 / 24)
    positive("violation > .0087", 2 * RLO * Q(".841") * Q(".006") - Q(".0087"))
    positive("q lower", 3 - S**2 - (RHI + Q(".841")) ** 2)
    positive("q upper", S**2 + Q(3, 4) + Y**2 + 2 * RLO * Y * THETA - 3)
    radial("A0 pin radius", 3 - (S + T) ** 2, PR0, QR0)
    radial("A1/A2 pin radius", 3 - S**2 - T**2 + S * T, Q(".846"), QR1)
    positive("H exterior and high", min(S - Q(".21"), S**2 + Q(3, 4) - LOW2))
    positive("H norm < .93", Q(".93") ** 2 - S**2 - Q(3, 4))
    positive("A0 pins low", LOW2 - T**2 - QR0**2)
    positive("A1/A2 pins high inside band", min(
        T**2 + Q(".846") ** 2 - LOW2,
        Q(".21") - T,
        Q(".87") - QR1,
    ))
    positive("Y low and unpatched", min(LOW2 - Y_COARSE**2, Q(".97") - Y_COARSE))

    b0, b1 = Q(446, 71 * 19), 2 * PI_HI / 19
    positive("coarse net", COARSE**2 - 2 * (PI_HI / 8) ** 2)
    positive("coarse meridian neighbour", Q(1, 4) - Q(4, 19))
    positive("coarse defect cosine", SUPPORT - 1 + b0**2 / 2 - b1**4 / 24)
    cos_lo = 1 - b1**2 / 2
    positive("coarse q upper", S**2 + Q(3, 4) + Y_COARSE**2
             + 2 * RLO * Y_COARSE * cos_lo - 3)


def edges() -> None:
    """Bound all short role pairs and certify the cycle and the H matching."""
    target = Q(3, 2) - S**2
    positive("circle lower", 3 * (Q(3, 4) - DL**2) - (target - 2 * S * DL) ** 2)
    positive("circle upper", (target - 2 * S * DU) ** 2 - 3 * (Q(3, 4) - DU**2))
    positive("root signs", target - 2 * S * DU)
    positive("unique root", (3 + 4 * S**2) * DL - 2 * S * target)
    positive("circle transverse lower", Q(3, 4) - DU**2 - LL**2)
    positive("circle transverse upper", LU**2 + DL**2 - Q(3, 4))
    for role, bound in {
        "pin pair": 3 * T**2 + (2 * QR1) ** 2,
        "two Y": (2 * Y_COARSE) ** 2,
        "pin and Y": T**2 + (QR1 + Y_COARSE) ** 2,
        "circle and pin": (DU + T) ** 2 + (LU + QR1) ** 2,
        "circle and Y": DU**2 + (LU + Y_COARSE) ** 2,
        "contact and circle": Q(7, 4) + 2 * DU,
        "contact and Y": 1 + Y_COARSE**2,
        "contact and pin": 1 + T**2 + QR1**2 + T,
        "contact and H": Q(7, 4) + S**2 + 2 * S,
    }.items():
        positive(role, D2 - bound)
    tagged_high_edges()
    c = Q(".988")
    positive("small-angle sine", 1 - c - (PI_HI / ROWS) ** 2 / 6)
    positive("minimum latitude sine", c * Q(3, ROWS) - Q(".24"))
    spacing = min(2 * c * Q(3, 2 * ROWS), 2 * Q(".24") * c * Q(3, COLS))
    positive("far antipodal chord", Q(".005") ** 2 - EPS / (RLO * PR0))
    positive("far radial pairs unique", spacing - Q(".011"))
    positive("H-circle W bearing", Q(".01") ** 2 - EPS / (S * DL))
    positive("H-circle transverse bearing", Q(".006") ** 2 - EPS / (RLO * LL))
    equatorial = min(2 * c * Q(3, 2 * ROWS), 2 * c * Q(3, COLS))
    positive("isolated equatorial axis", equatorial - Q(".016"))
    positive("H-circle j nonzero", 2 * target * (c * Q(3, CIRCLE)) ** 2 - EPS)
    positive("circle far", EPS - 3 * (PI_HI / (2 * CIRCLE)) ** 2)
    positive("circle short", 3 * (c * Q(9, 2 * CIRCLE)) ** 2 - EPS)
    if gcd((CIRCLE - 1) // 2, CIRCLE) != 1:
        fail("circle splits")


def tagged_high_edges() -> None:
    """Check the two asymmetric additions and their owner loans."""
    goal = Q(9, 4) - N
    positive("O longitudinal positive", goal / 2 - A * DU)
    positive("O longitudinal upper", Q(".25") * LL - goal / 2 + A * DL)
    positive("O transverse", min(N - A**2 - Q(".25") ** 2, B**2 - N + A**2))
    positive("O and circle far", EPS - goal * (PI_HI / (3 * CIRCLE)) ** 2 / 2)
    for role, bound in {
        "O pair": 3 * (A**2 + Q(".25") ** 2),
        "O and H": A**2 + S**2 - A * S + (B + RHI) ** 2,
        "O and Y": A**2 + (B + Y_COARSE) ** 2,
        "O and pin": A**2 + T**2 + A * T + (B + QR1) ** 2,
        "O and contact": N + 1 + A,
        "O and compatible frozen owner low": N + LOW2 + 2 * B * Q(".867"),
    }.items():
        positive(role, D2 - bound)


def frames() -> None:
    """Check both all-frame vetoes and explicit residual mixed edges."""
    z, gl, gu = Q(".771"), Q(".636"), Q(".637")
    dist = COVER + NET
    positive("target gap norm", min(1 - z**2 - gl**2, gu**2 + z**2 - 1))
    vlo, vhi = z - gu / 2, z - gl / 2
    lip = Q("1.341")
    positive("tangent slope", lip**2 - 2 + vlo**2)
    low_score = vlo * (1 - dist**2 / 2) - lip * dist
    positive("all pins top", T + PR0 * low_score - Q(".4"))
    positive("negative H residual", TOP - S / 2 + RLO * (z - dist))
    positive("dual-sectors excluded", RLO * (z - dist) - Q(".53"))
    positive("wings excluded", Q(".71") - RHI * (gu + dist))
    positive("strip tangent slope", Q("1.024") ** 2 - Q(5, 4) + vlo**2)
    positive("Y strip score", TOP - Y * (vhi + Q("1.024") * NET))
    positive("Y strip height", Q(".7") - Y * (z + NET))
    positive("Y strip coordinates", min(gl - NET, Q(".063") - Y * NET))
    positive("odd circle residual at c0", TOP - DU + LL / 2)
    positive("H residual in circle frame", TOP - S / 2 + RLO / 2)
    positive("coarse defect residual", TOP - Y_COARSE * 2 * PI_HI / 19)
    cap = 1 - COARSE**2 / 2
    positive("coarse pins top", T + PR0 * (cap - COARSE) - Q(".4"))
    positive("coarse negative H residual", TOP - S / 2 + RLO * cap)
    positive("coarse dual and wings excluded", min(
        RLO * cap - Q(".53"), Q(".71") - RHI * COARSE,
    ))


def general_screens() -> None:
    """Check the relaxed support and simultaneous sector bounds."""
    a, q, r, lateral = Q(".45"), Q(".049"), Q(".74"), Q(".374")
    positive("q from far", D2 - 2 - 2 * (a + q))
    positive("r from high cutoff", LOW2 - a**2 - r**2)
    angular2 = 2 * (1 - SUPPORT) + EPS / (q * r)
    positive("same sector lateral", lateral**2 - Q(4, 3) * angular2)
    positive("opposite polar signs", min(1 - angular2, 1 - lateral**2 - Q(".927")**2))
    positive("positive high score", Q(".55") * r - Q(".4"))
    positive("positive neighbour max", D2 - max(Q("2.36"), Q(19, 11) ** 2))
    positive("dense menu exceeds support", THETA - SUPPORT)

    axis2, w2, norm2 = Q(".61") ** 2, Q(".35") ** 2, Q(".93") ** 2
    low_band2 = Q(".9") ** 2
    positive("open band of axes", axis2 - Q(1, 3))
    positive("four-line band barrier", Q(3, 7) - axis2)
    positive("other reserve norm", low_band2 - max(LOW2, Q(".21")**2 + Q(".87")**2))
    gram = (1 + axis2) / 2
    positive("two intermediate highs", D2 - 2 * (norm2 + w2 + gram * (norm2 - w2)))
    m2 = ((D2 - norm2 - low_band2) / 2) ** 2
    k = (1 + 3 * axis2) / 4
    positive("mixed deficit sign", D2 - norm2 - low_band2)
    positive("high vs low or cylinder", m2 - low_band2 * (w2 + k * (norm2 - w2)))


def main() -> None:
    """Replay the closed scalar certificate without frame samples."""
    if argv[1:] not in ([], ["--mutate"]):
        fail("usage: sparse.py [--mutate]")
    shape(80 if argv[1:] else BETA_DEN)
    edges()
    frames()
    general_screens()
    high_sites = (ROWS - 1) * COLS + 2
    bound = 5 * high_sites + 24 * MENU**2 + 2 + CIRCLE + 5
    small = 5 * ((4 - 1) * 8 + 2) + CIRCLE + 5
    print(f"OK: dense fixture ≤{bound} points; coarse {small} points")  # noqa: T201


if __name__ == "__main__":
    main()
