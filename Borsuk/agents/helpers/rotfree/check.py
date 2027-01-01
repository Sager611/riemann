"""Verify the exact eight-tile signed bound from a fixed-depth replay."""
from fractions import Fraction as F
from pathlib import Path
import sys


def main() -> None:
    log, depth, eps, tau = sys.argv[1:]
    d, e, t = int(depth), F(eps), F(tau)
    assert 18 <= d <= 20 and 0 < e <= F(3, 25000) and 5*e == t <= F(1, 500)
    assert F(21, 100)**2-e*e/2 > F(1, 25)
    assert F(29, 50)**2 > F(1, 3)
    cross = F(29, 50)*F(21, 50)-F(21, 100)**2
    assert cross > 0 and 5*cross*cross > 4*F(21, 100)**2
    pi_lo, pi_hi = F(157, 50), F(22, 7)
    a, b, c = F(14143, 10000), F(61, 50), F(999, 1000)
    angle = F(17, 50)
    assert a*a > 2 and b*b < F(3, 2) and c*c < 1-t*t/2
    assert 2*a/pi_lo < F(901, 1000) and angle-angle**3/6 > F(1, 3)
    assert F(1, 8)+3*angle/(4*pi_lo)+3*t/(4*b*c) < F(208, 1000)
    assert 800*F(901, 1000)*F(208, 1000) < 152
    haar = F(9, 20)
    assert F(2237, 1000)**2 > 5 and 10/(pi_hi*pi_hi*F(2237, 1000)) > F(113, 250) > haar
    numerators: dict[int, int] = {}
    for line in Path(log).read_text().splitlines():
        if line.startswith("fixed "):
            _, tile, dep, leaves, num, slash, den, fingerprint, *_ = line.split()
            j = int(tile)
            assert j not in numerators and (int(dep), int(leaves), slash, den) == (d, 1 << d, "/", "2^94")
            assert len(fingerprint) == 16 and all(c in '0123456789abcdef' for c in fingerprint)
            numerators[j] = int(num)
    assert set(numerators) == set(range(1, 9))
    worst = max(numerators, key=numerators.__getitem__)
    s = F(numerators[worst], 1 << 94)
    bound = haar*s + 152*t
    if bound >= 0:
        raise SystemExit(f'failed: signed upper bound {bound} (approx {float(bound):.12f})')
    print(f'certified: tile {worst}; S={s}; signed upper bound <= {bound} (approx {float(bound):.12f})')


if __name__ == "__main__":
    main()
