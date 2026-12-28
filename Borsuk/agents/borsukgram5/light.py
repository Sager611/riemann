"""Rational endpoint checks for the deletion and rank-transfer constants."""

from fractions import Fraction as Q
from math import isqrt


def root(z: Q, up: bool = True) -> Q:
    k = 10**14
    return Q(isqrt(int(z * k * k)) + int(up), k)


def test(q: Q, target: Q) -> None:
    gamma2 = (q / (1 - q)) ** 2
    delta = (3 + root(1 + 8 * gamma2)) / (3 * root(1 - gamma2, False)) - Q(1, 3)
    print(float(q), float(gamma2), float(delta), float(delta * Q(9997, 10000)))
    assert Q(314, 1000) * (1 - gamma2) > Q(30922, 100000)
    assert Q(9997, 10000) * delta < target
    if target == Q(9999, 10000):
        assert Q(1, 20000) / (2 * Q(314, 1000)) < gamma2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    test(Q(99, 10000), Q(9999, 10000))
    test(Q(12, 1000), Q(1))
