"""Exact central-band exclusion and counterexample to a global radial bound."""

from fractions import Fraction as Q
from sys import argv

from chain_check import (
    GAP,
    B,
    Box,
    I,
    add,
    d2,
    dot,
    fixture,
    label,
    rational,
    require,
    scale,
    sub,
)

D = 10**9
MID = (-35515524, -35515524, -35515524, 487543879, 183913730, 183913730, 286690755, -34752318)
DIR = (14442764, 14442764, 14442764, 97643660, -204986489, -204986489, 254558262, 412790814)


def central_band(*, mutate: bool) -> None:
    """Forbid the co-labelled K4 if all four uncentred squared norms are in the band."""
    q, upper = Q(87, 200), Q(11, 25)
    a = Q(1, 2) - q
    mass, shift = 1 + 8 * a, 2 * a + 8 * a**2
    cheap = 2 * upper + shift - GAP
    t = Q(4, 25) if mutate else Q(149, 1000)
    b = 1 - B
    require(cheap < 2 * t**2, "same-wing product does not bound the smaller height")
    mode1 = (2 * q - 2 * t**2 + shift) / mass
    mode2 = (2 * q - 2 * b**2 + shift) / mass
    require(min(mode1, mode2) > 0 and mode1 * mode2 > cheap + 2 * t * b, "monochromatic-pair exclusion failed")
    r, e = Q(613, 1000), Q(1, 600)
    low_r2, hi_r2 = 3 * GAP / 4 - Q(3, 8), Q(3, 4) - 3 * GAP / 8
    require(hi_r2 < r**2 and Q(1, 16) + low_r2 - 2 * r * e > q, "centroid lower norm not in band")
    require(Q(1, 16) + hi_r2 + 2 * r * e + e**2 < upper, "centroid upper norm not in band")
    print("Central K4 exclusion: uncentred band [87/200, 11/25], centroid radius 1/600")


def complete(seed: tuple[int, ...], mass: int) -> Box:
    """Complete the first barycentric coordinate; the last entry is height."""
    require(len(seed) == 8, "bad seed length")
    return rational(tuple(Q(x, D) for x in (mass * D - sum(seed[:-1]), *seed)))


def radial_counter() -> None:
    """Construct a genuine unit pair with co-labelled ends above the radial limit."""
    pts = fixture(mutate=False)[0]
    m, v = complete(MID, 1), complete(DIR, 0)
    u = scale(v, I.p(Q(1, 2)) / dot(v, v).sqrt())
    x, y = add(m, u), sub(m, u)
    require(label(x) == label(y) == 4 and x[8].lo > 0 > y[8].hi, "wrong radial labels or wings")
    unit = d2(x, y)  # identity: d²(x,y)=4||u||²=1
    require(unit.lo <= 1 <= unit.hi and unit.hi - unit.lo < Q(1, 10**16), "unit pair changed")
    require(all(d2(w, p).hi < Q(99, 100) for w in (x, y) for p in pts), "pair is not strictly compatible")
    origin = rational((Q(1, 8),) * 8 + (Q(0),))
    total = d2(x, origin) + d2(y, origin)
    require(total.lo > Q(19, 25), "centred radial bound not refuted")
    print(f"Radial rule fails: hue-4 unit pair, centred squared norms sum {float(total.lo):.8f}")


def main() -> None:
    """Replay two exact checks; the mutant must fail the exclusion premise."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    central_band(mutate=bool(argv[1:]))
    radial_counter()


if __name__ == "__main__":
    main()
