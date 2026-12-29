"""Second check: explicit words and integer bounds in the five ambient coordinates."""

import sys
from fractions import Fraction as R
from math import lcm
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "borsukfive4"))
from cross import ceiling, expand


def verify(data: list[list[int]]) -> None:
    U = 100000000
    Q = 10**14
    r = R(data[0][0], 10**6)
    d = R(3, 8) - r
    mass = d / (R(1, 16) - d / 2)
    c = [R(1, 2), -R(1, 8), R(1, 16), -R(5, 128), R(7, 256), -R(21, 1024)]
    p = sum(abs(v) * mass**i for i, v in enumerate(c, 1))
    w = sum(abs(v) * 2 * i * mass ** (i - 1) for i, v in enumerate(c, 1))
    a = 1 - 1 / ceiling(1 / (1 - mass)) - p
    b = (ceiling(1 / (1 - mass)) - w) * mass / 4
    assert a >= 0 and b >= 0
    terms = [v * (mass / 4) ** i / 48 for i, v in enumerate(c, 1)]
    cost = [-((-mass / 4) ** i) / 8 for i in range(1, 7)]
    rerr = mass**7 / (32 * (1 - mass))
    norm = ceiling(R(2))
    minnorm = 1 / ceiling(R(1, 2))
    for block in data[10:]:
        assert len(block) == 8
        m, num, price, c1, c2, c3, c4, c5 = block
        assert m in (1, 2) and 0 <= num <= U and price >= 0
        # Direct lower estimates for the three mixed coefficients, scaled by Q.
        sections = []
        for j in (1, 2, 3):
            values = []
            for k in (1, m + 1):
                tail = ceiling(R(j * (4 - j), 4)) * (ceiling(R(4 - k, 4 * k)) * a + b)
                values.append(R(max(0, k + j - 4), k) - R(j, 4) + tail)
            start = (num * values[0] + (U - num) * values[1]) / U
            coeff = [start] + terms
            den = lcm(*(x.denominator for x in coeff))
            sections.append((den, [int(den * x) for x in coeff]))
        for count, rows in expand():
            diff = []
            for i, ci in enumerate((c1, c2, c3)):
                den, ts = sections[i]
                word = [count * U] + [
                    num * x + (U - num) * y for x, y in zip(rows[i], rows[3 * m + i], strict=True)
                ]
                val = sum(x * y for x, y in zip(ts, word, strict=True))
                factor = norm if val > 0 else minnorm
                low = (-Q * val * factor.numerator) // (count * U * den * factor.denominator)
                diff.append(low - ci * (Q // U))
            v = sum(x * y for x, y in zip(rows[-1], cost, strict=True)) / count - d - rerr
            credit = (Q * Q * (r - 1 + R(price, U) * v - R(c5, U))) // 1
            q = [0, *diff, 0]
            sq = (
                sum((x - y) ** 2 for x, y in zip(q[1:], q[:-1], strict=True)) + (c4 * (Q // U)) ** 2
            )
            assert sq <= 4 * credit
