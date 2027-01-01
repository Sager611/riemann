"""Verify the exact eight-tile signed bound from a fixed-depth replay."""
from fractions import Fraction as F
from pathlib import Path
import sys


def main() -> None:
    log, depth, eps, tau = sys.argv[1:]
    d, e, t = int(depth), F(eps), F(tau)
    assert 18 <= d <= 20 and 0 < e <= F(9, 100)*t and t <= F(1, 500)
    pi_lo, pi_hi = F(157, 50), F(22, 7)
    a, b, c = F(14143, 10000), F(61, 50), F(999, 1000)
    angle = F(17, 50)
    assert a*a > 2 and b*b < F(3, 2) and c*c < 1-t*t/2
    assert 2*a/pi_lo < F(901, 1000) and angle-angle**3/6 > F(1, 3)
    assert F(1, 8)+3*angle/(4*pi_lo)+3*t/(4*b*c) < F(208, 1000)
    assert 800*F(901, 1000)*F(208, 1000) < 152
    assert F(2237, 1000)**2 > 5 and 10/(pi_hi*pi_hi*F(2237, 1000)) > F(113, 250)
    eta = e*e/(4+e*e)
    assert 4*eta+2*eta*eta <= e*e
    numerators: dict[int, int] = {}
    for line in Path(log).read_text().splitlines():
        if line.startswith("fixed "):
            _, tile, dep, leaves, num, slash, den, *_ = line.split()
            j = int(tile)
            assert j not in numerators and (int(dep), int(leaves), slash, den) == (d, 1 << d, "/", "2^94")
            numerators[j] = int(num)
    assert set(numerators) == set(range(1, 9))
    s = F(max(numerators.values()), 1 << 94)
    assert s < 0
    bound = F(113, 250)*s + 152*t + 2800*e*e
    assert bound < -F(1, 100), bound
    print(f"certified: S={s}; signed upper bound <= {bound} (approx {float(bound):.12f})")
    if (e, t, d) == (F(1, 10000), F(1, 900), 18):
        assert bound < -F(7, 100)


if __name__ == "__main__":
    main()
