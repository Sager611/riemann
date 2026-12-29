"""Independent exact rational interval test for both cyclic obstructions."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("run with assertions")


def interval(x: F) -> tuple[F, F]:
    assert x > 0
    m = 10**30
    u = isqrt(x.numerator * m * m // x.denominator)
    assert u * u * x.denominator <= m * m * x.numerator < (u + 1) ** 2 * x.denominator
    return F(u, m), F(u + 1, m)


def verify(k: int, s: F, path: Path | None = None) -> None:
    h2 = 1 / (16 * s - 4)
    h0, h1 = interval(h2)
    a0, a1 = interval(F(3, 4) - h2)
    coords = []
    for row in (path or ROOT / f"polygon{k}.txt").read_text().splitlines():
        x, t = (F(int(u), 10**9) for u in row.split())
        assert t >= F(-1, 2)
        low, high = interval(F(3, 4) - x * x - t * t)
        for side in (-1, 1):
            dx = max(abs(x - side * a) for a in (a0, a1))
            dz = max(abs(low - h1), abs(high - h0))
            assert dx * dx + dz * dz + t * t < 1
        coords.append((x, low, high, t))
    assert len(coords) == 3 * k + 1
    count = 0
    for i, j in combinations(range(len(coords)), 2):
        if k <= j - i <= 2 * k + 1:
            x, y, z, t = coords[i]
            p, q, r, u = coords[j]
            lower = (x - p) ** 2 + (t - u) ** 2 + max(F(), y - r, q - z) ** 2
            assert lower > 1, (i, j)
            count += 1
    print(s, len(coords), count, "interval PASS")


def transfer() -> None:
    d = F(36, 107)
    eta = 3 * F(24, 10**6) / (1 - d)
    hi, lo = F("1.000055"), F(".999945")
    assert lo**2 < 1 - eta < 1 + eta < hi**2
    c = F(".99986")
    assert (c + (1 - c) * F(".6")) * hi < 1
    assert c * lo > F(".9998")
    print("neighbourhood PASS")


if __name__ == "__main__":
    verify(5, F(".357"))
    verify(24, F(".359028"))
    transfer()
