"""Check wave-2 scalar identities and compare the pilot solver with brute force."""
# ruff: noqa: INP001

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from sys import argv, stdout

import numpy as np
from grid2 import _solve


def _require(ok: bool) -> None:  # noqa: FBT001 -- conditions are test expressions.
    if not ok:
        msg = "wave-2 check failed"
        raise ValueError(msg)


def _gram(a: tuple[Q, ...], b: tuple[Q, ...]) -> Q:
    dot = sum((x * y for x, y in zip(a, b, strict=True)), Q(0))
    return (4 * dot - sum(a, Q(0)) * sum(b, Q(0))) / 3


def _scalars() -> None:
    t = Q(1, 100) if "--mutate" not in argv else Q(1, 2)
    a, b = (Q(1), t, t), (t, Q(1), Q(1))
    g = _gram(a, b)
    _require(g < 0 and 4 * g**2 > _gram(a, a) * _gram(b, b))
    x = (Q(51, 100), Q(49, 100), Q(0), Q(0))
    y = (Q(34, 100), Q(0), Q(33, 100), Q(33, 100))
    h2 = Q(1, 2) * (1 - sum(a**2 for a in x))
    k2 = Q(1, 2) * (1 - sum(a**2 for a in y))
    f = sum(a * b for a, b in zip(x, y, strict=True))
    _require((h2, k2, f) == (Q(2499, 10000), Q(3333, 10000), Q(1734, 10000)))
    _require(min(h2, k2) > Q(5, 32)**2 and 0 < f**2 < h2 * k2)
    _require((1 - 2 * Q(7, 16)**2)**2 / Q(5, 4)**2 - Q(1, 8)**2 == Q(5841, 25600))
    _require(min(Q(5841, 25600), Q(47, 192)) > Q(343, 1536) + Q(3, 1000))
    sqrt3_squared = 3
    _require(Q(12, 7)**2 < sqrt3_squared)
    _require(2 * Q(7, 16)**2 / Q(12, 7) == Q(343, 1536))


def _angles() -> None:
    def m(a: int, b: int) -> int:
        return max(1, a + b - 4)

    sizes = list(combinations_with_replacement(range(1, 5), 2))
    minima = tuple(
        min(
            6 * (m(a, b) * m(aa, bb) + m(a, bb) * m(aa, b))
            - a * b * (aa - 1) * (bb - 1)
            for b, bb in sizes
        )
        for a, aa in sizes
    )
    _require(minima == (12, 6, 8, 12, 0, 0, 0, 0, 6, 12))
    _require(4 / Q(3, 8) + 6 == Q(50, 3) and Q(50, 3)**2 > 3 * 4**2)


def _path() -> None:
    d, h, c, w2 = Q(1, 40), Q(2, 5), Q(1, 128), Q(19, 100)
    one = Q(1)
    s = 1 + 4 * d
    _require((s**2 + Q(31, 200)) / 2 == 1 - 2 * h**2 + 4 * d**2)
    _require(w2 + h**2 + d == Q(3, 8))
    _require(1 + 4 * d**2 - 2 * h**2 * c == one)
    _require(w2 + (h + Q(1, 2))**2 == one)
    _require(w2 + h**2 + Q(1, 4) + h * c == Q(3, 5) + Q(1, 320))


def _compare() -> None:
    pairs = ((0, 1), (0, 2), (1, 2))
    graphs = [edges for n in range(4) for edges in combinations(pairs, n)]
    labelings = list(product(range(4), repeat=3))
    count = 0
    for ae, be, labels in product(graphs, graphs, labelings):
        expected = any(
            all(label != 0 or not s for label, s in zip(labels, bits, strict=True))
            and all(bits[i] or bits[j] for i, j in ae)
            and all(not (bits[i] and bits[j]) or labels[i] != labels[j] for i, j in be)
            for bits in product((False, True), repeat=3)
        )
        actual = _solve(
            3, np.array(ae, dtype=np.int64), np.array(be, dtype=np.int64),
            np.array(labels, dtype=np.int64),
        )
        _require(expected == actual)
        count += 1
    stdout.write(f"SCC agrees with brute force on {count} three-vertex formulas\n")


if __name__ == "__main__":
    _scalars()
    _angles()
    _path()
    stdout.write("Exact arithmetic OK\n")
    _compare()
