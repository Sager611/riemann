"""Exact scalar checks for REVIEW_REQUEST, §§2–5 (no geometry assumed by the script)."""

from fractions import Fraction as Q
from sys import argv


def require(condition: bool, label: str) -> None:
    if not condition:
        raise ValueError(label)


def main() -> None:
    require(argv[1:] in ([], ["--mutate"]), "usage: check.py [--mutate]")
    q = Q(1, 200)
    require(Q(5, 8) + q**2 + Q(25, 24) * Q(5, 14) < 1, "affine contacts")
    require(Q(1, 2450) > 2 * q**2, "affine cross distances")
    require(Q(1, 2) + q**2 + q < 1, "affine sphere distances")
    require(Q(1, 8) + q**2 < Q(1, 4), "affine ball")
    require(Q(5, 8) + Q(1, 72) + Q(5, 14) < 1, "sharpness contact slack")
    for a, coefficient in [(Q(1, 8), Q(1)), (Q(5, 32), Q(1)), (Q(21, 128), Q(3, 10))]:
        require(a * (1 + coefficient * a**2) < Q(1, 6), "mixed pair slack")

    delta, eta = Q(1, 20), Q(2, 15)
    m = (Q(121, 200), Q(119, 200), Q(0), Q(0))
    eps = Q(1, 100) if argv[1:] else Q(1, 200)
    n = (Q(23, 45) + eps, Q(0), Q(23, 45) - eps / 2, Q(23, 45) - eps / 2)
    g = m[0] * n[0] - 4 * delta * eta
    require(Q(7, 25) < g < Q(286, 1000), "same-contact unit-pair slack")
    for mass, deficit in [(m, delta), (n, eta)]:
        require(sum(mass) == 1 + 4 * deficit, "shifted barycentric sum")
        require(all(x == 0 or x > Q(1, 2) for x in mass), "positive barycentric entries")
        require(mass[0] > max(mass[1:]), "strict nearest contact")
        height2 = (1 + 4 * deficit**2 - sum(x**2 for x in mass)) / 2
        require(Q(143, 1000) < height2 < Q(29, 200), "height bounds")
    q = Q(7, 48)
    small_entry_base = Q(3, 8) - q**2
    require(small_entry_base > 0 and small_entry_base**2 > Q(1, 8), "doublet contact slack")
    require(Q(1, 4) + Q(7, 20) == Q(3, 5) and Q(7, 20)**2 < Q(1, 8), "large entry")
    require(Q(7, 30) > 2 * q * Q(2, 5), "cross orbit slack")
    require(1 + 4 * q**2 == Q(625, 576) > Q(101, 100), "witness orbit cap")
    require(Q(29, 200) * Q(1, 160) / (4 * q**2) < Q(1, 64), "six-dimensional cutoff")
    require(2 * Q(707, 1000)**2 < 1, "cone radical bound")
    require(Q(29, 200) * Q(293, 500) < 4 * q**2, "eight-dimensional cutoff")

    require(Q(303, 97) < Q(9, 5)**2, "star derivative")
    require(Q(433, 250)**2 < 3, "star radical bound")
    require(Q(44, 105) + Q(27, 2000) < Q(433, 1000), "star threshold")
    print("Exact scalar checks passed (affine, cutoff, 10-point witness, star).")


if __name__ == "__main__":
    main()
